"""Where the intergenic classes are: all intergenic sequence, proximal 5', proximal 3' and distal.

Replaces ``notebooks/01_location_inter_intragenic.ipynb``, which was removed on 2026-11-24.
Decisions taken 2026-11-24:

1. Genic = protein-coding genes only, the same set as ``ud genic-coords``. Every non-coding gene
   (lncRNA, pseudogenes, small RNAs and all other biotypes) is counted as intergenic: it does not
   bound a gap, is not a flanking gene and receives no proximal window. The one exception follows
   from the definition: a non-coding gene, or the part of one, that lies inside a protein-coding
   gene span stays genic, because those positions belong to that protein-coding gene.
2. Intergenic = the whole chromosome minus the merged protein-coding gene spans, including the
   stretch before the first gene and after the last one. The spans are the ``genes_merged`` of
   :func:`estimating_ud.genic_coords.build_partition`, so the tables written here are the exact
   complement of ``genic_coordinates/chrom<chr>_genes_merged.tsv``.
3. Labels are strand-aware: upstream of the flanking gene is proximal 5', downstream is proximal 3'.
   The flanking gene of a gap edge is the gene whose start or stop is that edge.
4. The proximal distance is 3 kb (the notebook used 5 kb); ``--proximal-distance`` changes it.
5. A gap at least twice the distance long gives one window on each side and distal sequence in the
   middle. In a shorter gap there is no distal sequence, and 5' takes precedence in tandem gaps:
   between divergent genes (the gap is upstream of both) the whole gap is proximal 5'; between
   convergent genes (downstream of both) the whole gap is proximal 3'; between tandem genes
   (upstream of one, downstream of the other) the upstream window gets the full distance, or the
   whole gap if shorter, and proximal 3' gets what remains, if anything.
6. A gap at a chromosome end has one neighbouring gene: one window on the gene side, the rest distal.
7. The tables are written into ``<data root>/intergenic_coordinates``, replacing the tables the notebook
   wrote there (the user's decision of 2026-11-24: the earlier tables are no longer trusted).
   ``chrom<chr>-intragenic.tsv`` is rewritten as well: one row per protein-coding gene with its own strand,
   in place of the notebook's list of the genes of every biotype.

Every position of the intergenic table is in exactly one of proximal 5', proximal 3' and distal;
:func:`check_partition` refuses anything else before a table is written.

The notebook's own rules (genes of every biotype, 5 kb, labels by coordinate order) are not offered
here. The mode that reproduced its tables was removed, together with its tests, on 2026-11-24 at the
user's request, when every comparison with those tables was dropped.

Every interval is 0-based and half-open, ``[start, stop)``, in plus-strand genome coordinates: the
convention of the ``gene_attr`` table and of the ``--ref_coords`` files read by ``eti alignments``.

Repeats are NOT removed here. These tables say where each class lies; repeat positions inside them
are masked when the alignments are extracted (``eti alignments --mask`` for proximal and distal,
``--mask_shadow`` for ``intergenicAR``). Sizes computed from these tables therefore include repeat
positions. Extraction, filtering and model fitting of the classes are separate, later steps and are
not done by this module. In particular, alignments already extracted from earlier tables are not
replaced here: they correspond to the tables in the folder only once the classes are extracted again.

Write the per-chromosome tables with::

    ud intergenic-coords                 # all chromosomes
    ud intergenic-coords --chrm 22       # one chromosome
    ud intergenic-coords --outdir /some/dir

(``python -m estimating_ud.intergenic_coords`` does the same), which writes ``chrom<chr>-intragenic.tsv`` and
``chrom<chr>_{intergenic,proximal5_IG_coordinates,proximal3_IG_coordinates,distal_IG_coordinates}.tsv`` into
``<data root>/intergenic_coordinates``.
"""

from __future__ import annotations

import dataclasses
from pathlib import Path
from typing import Callable, Iterable, Sequence

from estimating_ud.genic_coords import (
    Gene,
    Interval,
    build_partition,
    genes_from_connection,
    merge,
    open_annotation,
    overlaps_between,
    subtract,
    total,
    write_ref_coords,
)

Row = tuple[int, int, int]  # start, stop, strand

PROXIMAL_DISTANCE = 3000
CLASSES = ("proximal5", "proximal3", "distal")
COORD_DIR = "intergenic_coordinates"
TABLE_SUFFIX = {
    "intragenic": "-intragenic.tsv",
    "intergenic": "_intergenic.tsv",
    "proximal5": "_proximal5_IG_coordinates.tsv",
    "proximal3": "_proximal3_IG_coordinates.tsv",
    "distal": "_distal_IG_coordinates.tsv",
}
COORD_TABLES = tuple(TABLE_SUFFIX)


# ---------------------------------------------------------------- one gap


def side_class(strand: int, side: str) -> str:
    """Class of the window next to a gene of ``strand`` that borders a gap on its ``side``.

    ``side`` is ``"low"`` for the low-coordinate end of the gap (the gene ends there) and
    ``"high"`` for the high-coordinate end (the gene starts there). After a plus-strand gene comes
    its downstream sequence; before it, its upstream sequence. A minus-strand gene is the reverse.
    """
    if strand not in (1, -1):
        msg = f"strand must be 1 or -1, got {strand!r}"
        raise ValueError(msg)
    if side not in ("low", "high"):
        msg = f"side must be 'low' or 'high', got {side!r}"
        raise ValueError(msg)
    downstream = (strand == 1) == (side == "low")
    return "proximal3" if downstream else "proximal5"


def split_gap(
    start: int,
    stop: int,
    low_strand: int | None,
    high_strand: int | None,
    distance: int = PROXIMAL_DISTANCE,
) -> dict[str, list[Row]]:
    """Divide one intergenic gap ``[start, stop)`` into proximal 5', proximal 3' and distal rows.

    ``low_strand`` is the strand of the gene that ends at ``start`` and ``high_strand`` of the gene
    that begins at ``stop``; ``None`` marks a chromosome end. A proximal row carries the strand of
    its gene, or 0 where the whole of a short gap takes one label from two genes of opposite
    strands (divergent or convergent neighbours). Distal rows carry 1.
    """
    if distance < 0:
        msg = f"the proximal distance cannot be negative, got {distance}"
        raise ValueError(msg)
    out: dict[str, list[Row]] = {name: [] for name in CLASSES}
    if stop <= start:
        return out

    def add(name: str, a: int, b: int, strand: int) -> None:
        if b > a:
            out[name].append((a, b, strand))

    low = side_class(low_strand, "low") if low_strand is not None else None
    high = side_class(high_strand, "high") if high_strand is not None else None
    if low is None and high is None:
        add("distal", start, stop, 1)
    elif high is None:  # after the last gene
        cut = min(stop, start + distance)
        add(low, start, cut, low_strand)
        add("distal", cut, stop, 1)
    elif low is None:  # before the first gene
        cut = max(start, stop - distance)
        add("distal", start, cut, 1)
        add(high, cut, stop, high_strand)
    elif stop - start >= 2 * distance:
        add(low, start, start + distance, low_strand)
        add("distal", start + distance, stop - distance, 1)
        add(high, stop - distance, stop, high_strand)
    elif low == high:  # divergent (5' of both) or convergent (3' of both): one label for the gap
        add(low, start, stop, 0)
    elif high == "proximal5":  # tandem, plus strand: the upstream window is at the high end
        cut = max(start, stop - distance)
        add("proximal3", start, cut, low_strand)
        add("proximal5", cut, stop, high_strand)
    else:  # tandem, minus strand: the upstream window is at the low end
        cut = min(stop, start + distance)
        add("proximal5", start, cut, low_strand)
        add("proximal3", cut, stop, high_strand)
    return out


# ---------------------------------------------------------------- one chromosome


@dataclasses.dataclass(frozen=True)
class Block:
    """A merged protein-coding gene span with the strands of the genes at its two edges."""

    start: int
    stop: int
    low_strands: frozenset[int]  # of the genes that start at ``start``
    high_strands: frozenset[int]  # of the genes that end at ``stop``


def gene_blocks(genes: Iterable[Gene]) -> list[Block]:
    """Merged gene spans of one chromosome, as ``genic_coords.build_partition`` merges them."""
    genes = list(genes)
    if not genes:
        return []
    starts: dict[int, set[int]] = {}
    stops: dict[int, set[int]] = {}
    for gene in genes:
        starts.setdefault(min(gene.start, gene.stop), set()).add(gene.strand)
        stops.setdefault(max(gene.start, gene.stop), set()).add(gene.strand)
    spans = build_partition(genes).genes_merged
    return [Block(start, stop, frozenset(starts[start]), frozenset(stops[stop])) for start, stop in spans]


def _flank_strand(strands: frozenset[int], position: int) -> int:
    if len(strands) != 1:
        msg = (
            f"genes of both strands share the gap edge at position {position}; "
            "the rules do not say which one labels the neighbouring window"
        )
        raise ValueError(msg)
    return next(iter(strands))


@dataclasses.dataclass
class IntergenicPartition:
    """Intergenic sequence of one chromosome and its division into three disjoint classes."""

    genic: list[Interval]
    intergenic: list[Interval]
    proximal5: list[Row]
    proximal3: list[Row]
    distal: list[Row]
    chrom_length: int

    def classes(self) -> dict[str, list[Interval]]:
        return {name: [(start, stop) for start, stop, _ in getattr(self, name)] for name in CLASSES}

    def sizes(self) -> dict[str, int]:
        sizes = {"genic": total(self.genic), "intergenic": total(self.intergenic)}
        sizes.update({name: total(intervals) for name, intervals in self.classes().items()})
        return sizes


def build_intergenic(
    genes: Iterable[Gene],
    chrom_length: int,
    distance: int = PROXIMAL_DISTANCE,
) -> IntergenicPartition:
    """Intergenic sequence of one chromosome, split by distance to the neighbouring genes.

    ``genes`` are the genes that count as genic (protein-coding genes in the corrected mode);
    everything else on the chromosome, non-coding genes included, is intergenic.
    """
    blocks = gene_blocks(genes)
    if not blocks:
        msg = "no genes given: a chromosome without genic sequence has no proximal or distal classes"
        raise ValueError(msg)
    if blocks[0].start < 0 or blocks[-1].stop > chrom_length:
        msg = f"genes span {blocks[0].start}-{blocks[-1].stop}, outside a chromosome of length {chrom_length}"
        raise ValueError(msg)
    genic = [(block.start, block.stop) for block in blocks]
    rows: dict[str, list[Row]] = {name: [] for name in CLASSES}

    def take(start: int, stop: int, low: frozenset[int] | None, high: frozenset[int] | None) -> None:
        if stop <= start:
            return
        low_strand = _flank_strand(low, start) if low is not None else None
        high_strand = _flank_strand(high, stop) if high is not None else None
        for name, part in split_gap(start, stop, low_strand, high_strand, distance).items():
            rows[name].extend(part)

    take(0, blocks[0].start, None, blocks[0].low_strands)
    for before, after in zip(blocks, blocks[1:]):
        take(before.stop, after.start, before.high_strands, after.low_strands)
    take(blocks[-1].stop, chrom_length, blocks[-1].high_strands, None)
    return IntergenicPartition(
        genic=genic,
        intergenic=subtract([(0, chrom_length)], genic),
        proximal5=rows["proximal5"],
        proximal3=rows["proximal3"],
        distal=rows["distal"],
        chrom_length=chrom_length,
    )


def check_partition(part: IntergenicPartition) -> None:
    """Raise unless the classes divide the intergenic sequence, and it and the genes the chromosome."""
    classes = part.classes()
    problems = []
    for name, intervals in classes.items():
        empty = sum(stop <= start for start, stop in intervals)
        if empty:
            problems.append(f"{empty} empty or inverted rows in {name}")
    shared = overlaps_between(classes)
    if shared:
        problems.append(f"classes overlap: {shared}")
    if merge(iv for intervals in classes.values() for iv in intervals) != merge(part.intergenic):
        problems.append("proximal 5', proximal 3' and distal together do not equal the intergenic sequence")
    shared = overlaps_between({"genic": part.genic, "intergenic": part.intergenic})
    if shared:
        problems.append(f"genic and intergenic overlap: {shared}")
    if merge([*part.genic, *part.intergenic]) != [(0, part.chrom_length)]:
        problems.append("genic and intergenic together do not equal the chromosome")
    if problems:
        raise RuntimeError("; ".join(problems))


def gene_rows(genes: Iterable[Gene], seqid: str, species: str = "homo_sapiens") -> list[tuple]:
    """Rows of the ``-intragenic`` table: one per gene with its own strand, sorted by start, stop and gene ID."""
    spans = sorted((min(g.start, g.stop), max(g.start, g.stop), g.stable_id, g.strand) for g in genes)
    return [(species, seqid, start, stop, strand) for start, stop, _, strand in spans]


def ref_coords_rows(part: IntergenicPartition, name: str, seqid: str, species: str = "homo_sapiens") -> list[tuple]:
    """Rows for an ``eti alignments --ref_coords`` file: species, seqid, start, stop, strand."""
    if name == "intergenic":
        return [(species, seqid, start, stop, 1) for start, stop in part.intergenic]
    return [(species, seqid, start, stop, strand) for start, stop, strand in getattr(part, name)]


# ---------------------------------------------------------------- reading the install


def open_chromosome_lengths(config, genome_name: str) -> Callable[[str], int]:
    """Function giving the length of a chromosome of the installed genome, read from its sequence store.

    The store is opened read-only and no sequence is read.
    """
    import cogent3_h5seqs
    from ensembl_tui import _genome as eti_genome

    path = Path(config.installed_genome(species=genome_name)) / eti_genome.SEQ_STORE_NAME
    store = cogent3_h5seqs.load_seqs_data_unaligned(path, mode="r")
    return lambda seqid: int(store.get_seq_length(str(seqid)))


# ---------------------------------------------------------------- writing the tables


def coord_table_path(outdir: Path, seqid: str, name: str) -> Path:
    return Path(outdir) / f"chrom{seqid}{TABLE_SUFFIX[name]}"


def write_chromosome(
    conn,
    seqid: str,
    outdir: Path,
    chrom_length: int,
    distance: int = PROXIMAL_DISTANCE,
    species: str = "homo_sapiens",
) -> dict[str, int]:
    """Write the ``--ref_coords`` tables of one chromosome; return the size of every class.

    ``-intragenic`` lists the protein-coding genes; the other four tables divide the rest of the chromosome.
    """
    genes = genes_from_connection(conn, seqid)  # protein-coding genes only
    if not genes:
        msg = f"no protein-coding genes found on chromosome {seqid!r}"
        raise ValueError(msg)
    part = build_intergenic(genes, chrom_length, distance)
    try:
        check_partition(part)
    except RuntimeError as error:
        msg = f"chromosome {seqid}: refusing to write tables: {error}"
        raise RuntimeError(msg) from error
    tables = {"intragenic": gene_rows(genes, str(seqid), species)}
    tables.update({name: ref_coords_rows(part, name, str(seqid), species) for name in ("intergenic", *CLASSES)})
    for name in COORD_TABLES:
        write_ref_coords(coord_table_path(outdir, seqid, name), tables[name])
    return part.sizes()


def run(
    data_root: Path,
    chromosomes: Iterable[str],
    outdir: Path | None = None,
    proximal_distance: int = PROXIMAL_DISTANCE,
    report=None,
) -> list[Path]:
    """Write the coordinate tables of every chromosome in ``chromosomes``; return the paths written.

    Without ``outdir`` the tables go to ``<data root>/intergenic_coordinates`` and replace the ones there.
    ``report``, if given, is called with one line of class sizes per chromosome and a total line.
    """
    data_root = Path(data_root)
    outdir = Path(outdir) if outdir else data_root / COORD_DIR
    conn, genome_name, config = open_annotation(data_root / "install")
    length_of = open_chromosome_lengths(config, genome_name)
    totals: dict[str, int] = {}
    written = []
    for seqid in (str(seqid) for seqid in chromosomes):
        sizes = write_chromosome(conn, seqid, outdir, length_of(seqid), proximal_distance, species=genome_name)
        for name, size in sizes.items():
            totals[name] = totals.get(name, 0) + size
        if report:
            report(f"chromosome {seqid}: " + ", ".join(f"{name} {size}" for name, size in sizes.items()))
        written.extend(coord_table_path(outdir, seqid, name) for name in COORD_TABLES)
    if report:
        report("total: " + ", ".join(f"{name} {size}" for name, size in totals.items()))
    return written


def main(argv: Sequence[str] | None = None) -> int:
    import argparse

    from estimating_ud.config import data_root
    from estimating_ud.regions import CHROMOSOMES

    parser = argparse.ArgumentParser(
        prog="python -m estimating_ud.intergenic_coords",
        description="Write the gene, intergenic, proximal 5', proximal 3' and distal coordinate tables read by eti alignments --ref_coords.",
    )
    parser.add_argument("--chrm", action="append", help="chromosome; repeat for several (default: 1-22, X, Y)")
    parser.add_argument("--data-root", default=None, help="alignment download root (default: DATA_HUMCHIMPORANGOR114)")
    parser.add_argument("--outdir", default=None, help=f"default: <data root>/{COORD_DIR}, replacing the tables there")
    parser.add_argument("--proximal-distance", type=int, default=PROXIMAL_DISTANCE,
                        help=f"bases next to a gene that count as proximal (default: {PROXIMAL_DISTANCE})")
    args = parser.parse_args(argv)

    written = run(data_root(args.data_root), args.chrm or CHROMOSOMES, args.outdir,
                  proximal_distance=args.proximal_distance, report=lambda line: print(line, flush=True))
    print(f"tables written to {written[0].parent}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
