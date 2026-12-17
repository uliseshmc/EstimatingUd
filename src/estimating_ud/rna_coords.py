"""Where the intergenic RNA class is: transcripts of RNA genes outside the protein-coding gene spans.

Decisions taken 2026-12-14 (the user's; ``docs/todo.md``, "After the RNA-masked extraction"):

1. RNA sequence = every transcript, from its start to its stop, introns and exons, of every gene
   whose gene biotype is one of :data:`RNA_BIOTYPES`, the ten names at the top of
   ``RNA_allAR_1column.txt``. The gene biotype decides, not the transcript biotype: a
   ``retained_intron`` transcript of an lncRNA gene counts, an lncRNA-like transcript of a
   protein-coding gene does not. (The first version of this module, of the same day, took the
   exons only.)
2. Intergenic = outside the merged protein-coding gene spans, the ``genes_merged`` of
   :func:`estimating_ud.genic_coords.build_partition`, as for ``ud intergenic-coords``. RNA
   transcript inside those spans is left out of the table (there is no intronic RNA class).
3. Exons of genes of every other biotype are removed from the table: the pseudogene biotypes, TEC
   and the IG/TR segments (and ``artifact``, which overlaps nothing in Ensembl 114). Only their
   exons, of all transcripts, wherever they lie: also inside the intron of an RNA gene. RNA
   sequence inside the intron of a pseudogene stays.

So the table holds RNA genes only, no protein-coding gene and no exon of any other gene. On
chromosomes 1-22 of Ensembl 114 it is 700,716,445 bp in 32,061 rows, of which 47,832,685 bp are RNA
exon; 4,437,990 bp were removed by rule 3.

In Ensembl 114 the transcripts of an RNA gene together cover its whole span, so the table is also
"the RNA gene spans". That matters because ``eti`` masks a gene biotype name from the gene's start to
its stop: the proximal and distal intergenic classes are extracted with ``RNA_allAR_1column.txt``
since 2026-12-14, so their raw folders share no Human position with this class, and this class is
what was masked out of them, less the exons of rule 3. Alignments filtered from the earlier
extraction, with ``allAR_1column.txt``, hold every position of this class too. A chromosome where
a gene span and its transcripts differ outside the protein-coding genes, or where a transcript
reaches outside its gene's span, is refused here.

Repeats are NOT removed here. They are masked when the alignments are extracted
(``scripts/download/by_chromosome/intergenic_RNA.sh``: ``eti alignments --mask allAR_1column.txt``, each species
from its own annotation), which leaves 314,617,780 bp of the Human sequence unmasked on chromosomes
1-22. About 91% of that is intron, almost all of it lncRNA intron.

The class is one of ``regions.REGIONS`` since 2026-12-16, for its constraint: stages 3, 4 and 5 filter
it, fit it and measure it against intergenicAR like every non-cds region. Since 2026-12-17 it has a
U_T across the whole genome (``ud human-triplets`` counts it, ``ud mutability --sites wholegenome``
gives it a row), and the U_T on the sites in the trinucleotide model counts it too, on its gap-flank
alignment (``ud triplets-sitesin-trinucmodel``). It is one of the nine regions of U_obs.

Every interval is 0-based and half-open, ``[start, stop)``, in plus-strand genome coordinates: the
convention of ``gene_attr`` / ``transcript_attr`` and of the ``--ref_coords`` files.

Write the per-chromosome tables with::

    ud rna-coords                 # all chromosomes
    ud rna-coords --chrm 22       # one chromosome

(``python -m estimating_ud.rna_coords`` does the same), which writes
``<data root>/rna_coordinates/chrom<chr>_intergenic_RNA.tsv``. ``ud intergenic-coords`` must have
been run first: a table is written only if it lies inside
``<data root>/intergenic_coordinates/chrom<chr>_intergenic.tsv``.
"""

from __future__ import annotations

import dataclasses
from pathlib import Path
from typing import Iterable, Sequence

from estimating_ud import intergenic_coords
from estimating_ud.genic_coords import (
    REF_COORDS_HEADER,
    Interval,
    _spans,
    build_partition,
    genes_from_connection,
    intersect,
    merge,
    open_annotation,
    overlaps_between,
    strand_of,
    subtract,
    total,
    write_ref_coords,
)

# the gene biotypes at the top of RNA_allAR_1column.txt, which the proximal and distal wrappers mask
RNA_BIOTYPES = ("rRNA", "snRNA", "scaRNA", "snoRNA", "ribozyme", "miRNA", "vault_RNA", "misc_RNA", "lncRNA", "sRNA")
GENIC_BIOTYPE = "protein_coding"
TABLE = "intergenic_RNA"
COORD_DIR = "rna_coordinates"
SIZES = ("rna_transcripts", TABLE, "rows", "of_which_exon", "in_protein_coding_spans", "removed_other_biotypes")

# LEFT JOIN, so that a gene with no transcript is seen
EXON_SQL = """
SELECT ga.gene_id, ga.stable_id, ga.biotype, ga.start, ga.stop, ga.strand, ta.transcript_id, ta.transcript_spans
FROM gene_attr ga
LEFT JOIN transcript_attr ta ON ta.gene_id = ga.gene_id
WHERE ga.seqid = ?
ORDER BY ga.start, ga.stop, ga.stable_id, ta.transcript_id
"""


@dataclasses.dataclass(frozen=True)
class AnnotatedGene:
    """A gene of any biotype with all its transcripts: their merged exons and their merged spans."""

    stable_id: str
    biotype: str
    start: int
    stop: int
    strand: int
    exons: tuple[Interval, ...] = ()
    transcript_spans: tuple[Interval, ...] = ()  # each transcript from its first exon to its last, merged
    transcripts: int = 0


# ---------------------------------------------------------------- reading the install


def genes_with_all_exons(conn, seqid: str) -> list[AnnotatedGene]:
    """Every gene of one chromosome, of every biotype, with the exons and the span of all its transcripts."""
    found: dict[int, list] = {}
    for gene_id, stable_id, biotype, start, stop, strand, transcript_id, blob in conn.sql(EXON_SQL, params=(str(seqid),)).fetchall():
        gene = found.setdefault(gene_id, [str(stable_id), str(biotype), min(int(start), int(stop)), max(int(start), int(stop)),
                                          -1 if int(strand) < 0 else 1, [], [], 0])
        if transcript_id is not None:
            exons = _spans(blob)
            gene[5].extend(exons)
            if exons:
                gene[6].append((min(a for a, _ in exons), max(b for _, b in exons)))
            gene[7] += 1
    return [AnnotatedGene(stable_id, biotype, start, stop, strand, tuple(merge(exons)), tuple(merge(spans)), transcripts)
            for stable_id, biotype, start, stop, strand, exons, spans, transcripts in found.values()]


def check_biotypes(conn) -> dict[str, int]:
    """Genes of each RNA biotype in the whole annotation; raise if one of the ten names selects none.

    The names are matched exactly, as ``eti`` matches them. A name that selects no gene would leave
    its RNA out of the table without a word.
    """
    counts = dict(conn.sql("SELECT biotype, count(*) FROM gene_attr GROUP BY biotype").fetchall())
    missing = [name for name in RNA_BIOTYPES if not counts.get(name)]
    if missing:
        msg = f"no gene of the annotation has the biotype {', '.join(missing)}; the RNA biotype names do not fit this install"
        raise ValueError(msg)
    return {name: int(counts[name]) for name in RNA_BIOTYPES}


def read_ref_coords(path: Path, seqid: str) -> list[Interval]:
    """Merged intervals of a ``--ref_coords`` table of one chromosome."""
    lines = Path(path).read_text().splitlines()
    if not lines or tuple(lines[0].split("\t")) != REF_COORDS_HEADER:
        msg = f"{path} does not start with the header {REF_COORDS_HEADER}"
        raise ValueError(msg)
    intervals = []
    for line in lines[1:]:
        _, chrom, start, stop, _ = line.split("\t")
        if chrom != str(seqid):
            msg = f"{path} holds a row of chromosome {chrom!r}, expected {seqid!r}"
            raise ValueError(msg)
        intervals.append((int(start), int(stop)))
    return merge(intervals)


# ---------------------------------------------------------------- one chromosome


@dataclasses.dataclass
class RnaPartition:
    """RNA transcripts of one chromosome, and the part of them that is the intergenic RNA class."""

    rna_transcripts: list[Interval]  # merged spans of all transcripts of the RNA genes, introns included
    rna_exons: list[Interval]  # their merged exons, for the report only
    intergenic_rna: list[Interval]  # the table
    in_genic: list[Interval]  # RNA transcript inside the protein-coding gene spans: left out
    removed: list[Interval]  # RNA transcript outside the spans that is an exon of a gene of another biotype
    genic: list[Interval]  # the merged protein-coding gene spans
    other_exons: list[Interval]  # merged exons of the genes that are neither protein-coding nor RNA
    plus: list[Interval]  # RNA transcripts of plus-strand genes, for the strand column
    minus: list[Interval]
    rna_genes: dict[str, int]  # genes of each RNA biotype on the chromosome
    kept_by_biotype: dict[str, int]  # bases of the table in transcripts of each RNA biotype
    removed_by_biotype: dict[str, int]  # bases removed on exons of each other biotype

    def sizes(self) -> dict[str, int]:
        return {
            "rna_transcripts": total(self.rna_transcripts),
            TABLE: total(self.intergenic_rna),
            "rows": len(self.intergenic_rna),
            "of_which_exon": total(intersect(self.intergenic_rna, self.rna_exons)),
            "in_protein_coding_spans": total(self.in_genic),
            "removed_other_biotypes": total(self.removed),
        }


def check_genes(genes: Iterable[AnnotatedGene]) -> None:
    """Raise if an RNA or protein-coding gene has an exon outside its span.

    ``eti`` masks an RNA gene from its start to its stop. A transcript that reaches outside that span
    would stay unmasked in the proximal and distal classes and be in this table too.
    """
    outside = [
        gene.stable_id
        for gene in genes
        if (gene.biotype in RNA_BIOTYPES or gene.biotype == GENIC_BIOTYPE)
        and gene.exons
        and (gene.exons[0][0] < gene.start or gene.exons[-1][1] > gene.stop)
    ]
    if outside:
        msg = f"{len(outside)} genes have an exon outside their span (for example {', '.join(outside[:5])})"
        raise ValueError(msg)


def build_intergenic_rna(genes: Iterable[AnnotatedGene], genic_spans: Sequence[Interval]) -> RnaPartition:
    """The intergenic RNA class of one chromosome.

    ``genes`` are all the genes of the chromosome (:func:`genes_with_all_exons`) and ``genic_spans``
    the merged protein-coding gene spans (``Partition.genes_merged``). The result is checked with
    :func:`check_partition` before it is returned.
    """
    genes = list(genes)
    check_genes(genes)
    genic = merge(genic_spans)
    rna_genes = [gene for gene in genes if gene.biotype in RNA_BIOTYPES]
    other_genes = [gene for gene in genes if gene.biotype not in RNA_BIOTYPES and gene.biotype != GENIC_BIOTYPE]
    rna = merge(iv for gene in rna_genes for iv in gene.transcript_spans)
    outside = subtract(rna, genic)
    # eti masks the gene span; the class is the transcripts. Outside the protein-coding genes the two
    # must be the same positions, or some would be masked in the other classes and missing here.
    gene_spans = subtract(merge((gene.start, gene.stop) for gene in rna_genes), genic)
    differ = total(subtract(gene_spans, outside)) + total(subtract(outside, gene_spans))
    if differ:
        msg = (
            f"{differ} positions outside the protein-coding genes are in the span of an RNA gene and in none "
            "of its transcripts (or the reverse); the class would not be what eti masks as that gene"
        )
        raise ValueError(msg)
    other_exons = merge(iv for gene in other_genes for iv in gene.exons)
    table = subtract(outside, other_exons)
    removed = intersect(outside, other_exons)

    def by_biotype(group: Sequence[AnnotatedGene], attribute: str, within: Sequence[Interval]) -> dict[str, int]:
        # genes of two biotypes can share positions, so these do not have to add up to the whole
        found: dict[str, list[Interval]] = {}
        for gene in group:
            found.setdefault(gene.biotype, []).extend(getattr(gene, attribute))
        return {biotype: total(intersect(within, merge(ivs))) for biotype, ivs in found.items()}

    counts: dict[str, int] = {}
    for gene in rna_genes:
        counts[gene.biotype] = counts.get(gene.biotype, 0) + 1
    part = RnaPartition(
        rna_transcripts=rna,
        rna_exons=merge(iv for gene in rna_genes for iv in gene.exons),
        intergenic_rna=table,
        in_genic=intersect(rna, genic),
        removed=removed,
        genic=genic,
        other_exons=other_exons,
        plus=merge(iv for gene in rna_genes if gene.strand == 1 for iv in gene.transcript_spans),
        minus=merge(iv for gene in rna_genes if gene.strand == -1 for iv in gene.transcript_spans),
        rna_genes=counts,
        kept_by_biotype=by_biotype(rna_genes, "transcript_spans", table),
        removed_by_biotype={k: v for k, v in by_biotype(other_genes, "exons", removed).items() if v},
    )
    check_partition(part)
    return part


def check_partition(part: RnaPartition) -> None:
    """Raise unless the table is RNA transcript only, outside every protein-coding gene and every other exon.

    The overlaps are found with :func:`genic_coords.overlaps_between`, a sweep that uses none of the
    interval functions the table was built with.
    """
    problems = []
    if any(stop <= start for start, stop in part.intergenic_rna):
        problems.append("the table holds an empty or inverted row")
    shared = overlaps_between({TABLE: part.intergenic_rna, "genic": part.genic, "other_exons": part.other_exons})
    shared = {pair: size for pair, size in shared.items() if TABLE in pair}
    if shared:
        problems.append(f"the table shares positions with what it must exclude, or with itself: {shared}")
    pieces = {TABLE: part.intergenic_rna, "in_genic": part.in_genic, "removed": part.removed}
    shared = overlaps_between(pieces)
    if shared:
        problems.append(f"the table, the part in gene spans and the removed part overlap: {shared}")
    if merge(iv for intervals in pieces.values() for iv in intervals) != merge(part.rna_transcripts):
        problems.append("the table, the part in gene spans and the removed part together are not the RNA transcripts")
    if merge(part.plus + part.minus) != merge(part.rna_transcripts):
        problems.append("the RNA transcripts of the two strands together are not the RNA transcripts")
    if problems:
        raise RuntimeError("; ".join(problems))


def ref_coords_rows(part: RnaPartition, seqid: str, species: str = "homo_sapiens") -> list[tuple]:
    """Rows for the ``eti alignments --ref_coords`` file: species, seqid, start, stop, strand.

    The strand is that of the RNA genes the row comes from, 0 where genes of both strands
    contribute; ``eti`` reads the column and does not use it.
    """
    return [(species, str(seqid), start, stop, strand_of((start, stop), part.plus, part.minus))
            for start, stop in part.intergenic_rna]


# ---------------------------------------------------------------- writing the tables


def coord_table_path(outdir: Path, seqid: str) -> Path:
    return Path(outdir) / f"chrom{seqid}_{TABLE}.tsv"


def write_chromosome(conn, seqid: str, outdir: Path, intergenic_table: Path, species: str = "homo_sapiens") -> RnaPartition:
    """Write the ``--ref_coords`` table of one chromosome and return its partition.

    ``intergenic_table`` is the chromosome's ``_intergenic.tsv`` of ``ud intergenic-coords``; nothing is
    written unless the RNA table lies inside it, so that the two commands agree on what is intergenic.
    """
    protein_coding = genes_from_connection(conn, seqid)
    if not protein_coding:
        msg = f"no protein-coding genes found on chromosome {seqid!r}"
        raise ValueError(msg)
    intergenic_table = Path(intergenic_table)
    if not intergenic_table.is_file():
        msg = f"{intergenic_table} does not exist; run `ud intergenic-coords` before `ud rna-coords`"
        raise FileNotFoundError(msg)
    try:
        part = build_intergenic_rna(genes_with_all_exons(conn, seqid), build_partition(protein_coding).genes_merged)
    except (ValueError, RuntimeError) as error:
        msg = f"chromosome {seqid}: refusing to write the table: {error}"
        raise type(error)(msg) from error
    if not part.intergenic_rna:
        msg = f"chromosome {seqid}: no intergenic RNA found; refusing to write an empty table"
        raise ValueError(msg)
    intergenic = read_ref_coords(intergenic_table, seqid)
    outside = total(part.intergenic_rna) - total(intersect(part.intergenic_rna, intergenic))
    if outside:
        msg = (
            f"chromosome {seqid}: {outside} positions of the RNA table are not in {intergenic_table}; "
            "the table there was written from another annotation or by other rules"
        )
        raise RuntimeError(msg)
    write_ref_coords(coord_table_path(outdir, seqid), ref_coords_rows(part, str(seqid), species))
    return part


def _by_biotype(counts: dict[str, int]) -> str:
    return ", ".join(f"{name} {size}" for name, size in sorted(counts.items(), key=lambda item: (-item[1], item[0]))) or "none"


def run(data_root: Path, chromosomes: Iterable[str], outdir: Path | None = None, report=None) -> list[Path]:
    """Write the intergenic RNA table of every chromosome in ``chromosomes``; return the paths written.

    ``report``, if given, is called with one line per chromosome (sizes, and the bases removed on
    exons of each other biotype) and four total lines.
    """
    data_root = Path(data_root)
    outdir = Path(outdir) if outdir else data_root / COORD_DIR
    conn, genome_name, _ = open_annotation(data_root / "install")
    check_biotypes(conn)
    totals = dict.fromkeys(SIZES, 0)
    genes: dict[str, int] = {}
    kept: dict[str, int] = {}
    removed: dict[str, int] = {}
    written = []
    for seqid in (str(seqid) for seqid in chromosomes):
        intergenic_table = intergenic_coords.coord_table_path(data_root / intergenic_coords.COORD_DIR, seqid, "intergenic")
        part = write_chromosome(conn, seqid, outdir, intergenic_table, species=genome_name)
        sizes = part.sizes()
        for name, size in sizes.items():
            totals[name] += size
        for sums, counts in ((genes, part.rna_genes), (kept, part.kept_by_biotype), (removed, part.removed_by_biotype)):
            for name, size in counts.items():
                sums[name] = sums.get(name, 0) + size
        if report:
            report(f"chromosome {seqid}: " + ", ".join(f"{name} {size}" for name, size in sizes.items())
                   + f"; removed on exons of: {_by_biotype(part.removed_by_biotype)}")
        written.append(coord_table_path(outdir, seqid))
    if report:
        report("total: " + ", ".join(f"{name} {size}" for name, size in totals.items()))
        report(f"RNA genes: {_by_biotype(genes)}")
        report(f"{TABLE} bases in transcripts of: {_by_biotype(kept)}")
        report(f"removed on exons of: {_by_biotype(removed)}")
    return written


def main(argv: Sequence[str] | None = None) -> int:
    import argparse

    from estimating_ud.config import data_root
    from estimating_ud.regions import CHROMOSOMES

    parser = argparse.ArgumentParser(
        prog="python -m estimating_ud.rna_coords",
        description="Write the intergenic RNA coordinate tables read by eti alignments --ref_coords.",
    )
    parser.add_argument("--chrm", action="append", help="chromosome; repeat for several (default: 1-22, X, Y)")
    parser.add_argument("--data-root", default=None, help="alignment download root (default: DATA_HUMCHIMPORANGOR114)")
    parser.add_argument("--outdir", default=None, help=f"default: <data root>/{COORD_DIR}")
    args = parser.parse_args(argv)

    written = run(data_root(args.data_root), args.chrm or CHROMOSOMES, args.outdir, report=lambda line: print(line, flush=True))
    print(f"tables written to {written[0].parent}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
