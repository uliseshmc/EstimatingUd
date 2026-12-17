"""Split one Human chromosome into blocks per genomic region (docs/by_chromosome/human_seqtodo_plan.md, chunk 1).

A block is one continuous stretch of the chromosome that belongs to a single region. It is a piece
of the Human genome itself, not an alignment block: only the gene annotation and the repeat
annotation of ``<data root>/install`` are used here, and no sequence, alignment or raw fragment is
read to build the blocks. The trinucleotides of the blocks are counted in a later step.

Each region is the set of positions ``eti alignments`` left unmasked when the region was extracted
for the constraint (``scripts/download/by_chromosome/<region>.sh``, the calls of 2026-12-14):

==============  ===================================================================================
cds             ``cds`` of :func:`estimating_ud.genic_coords.build_partition`; repeats are not removed
utr5, utr3      the same classes of the partition, minus the repeats of ``allAR_1column.txt``
introns         ``introns`` of the partition, minus the repeats of ``exons_allAR_1column.txt``
intronsAR       the repeats of ``focalAR_1column.txt`` inside ``introns`` of the partition
proximal5IG,    the classes of :func:`estimating_ud.intergenic_coords.build_intergenic`, minus what
proximal3IG,    ``RNA_allAR_1column.txt`` masks: the genes of its RNA biotypes, each from its start
distalIG        to its stop, and its repeats
intergenic_RNA  the table of :func:`estimating_ud.rna_coords.build_intergenic_rna` (the transcripts
                of those RNA genes outside the protein-coding gene spans, without the exons of
                genes of other biotypes), minus the repeats of ``allAR_1column.txt``
intergenicAR    the repeats of ``focalAR_1column.txt`` in the intergenic sequence, RNA genes included
other           every position of the chromosome in none of the regions above
==============  ===================================================================================

The RNA genes leave the three intergenic regions and are a region of their own since 2026-12-16;
before, the three were built with ``allAR_1column.txt`` and held them. What the RNA list masks
between the protein-coding genes is the RNA table plus the exons removed from it (pseudogenes, TEC,
IG/TR); those exons are in ``other``. :func:`build_blocks` refuses a chromosome where that is not so.

Decisions taken 2026-12-07 (recorded in the plan):

1. cds holds the canonical CDS of every protein-coding gene, not only the genes with an ortholog file.
2. intronsAR holds focal repeats inside introns only, so no exon enters and no position is counted twice.
4. cds, utr5 and utr3 blocks carry the strand of their gene: 1, -1, or 0 where genes of both strands
   give the same position to the same region. A stretch is cut wherever that strand changes, so
   pieces of genes on different strands stay separate blocks even when they touch. Blocks of every
   other region carry 1: they are read on the plus strand. So are the strand-0 blocks
   (:mod:`estimating_ud.triplet_counts`); each is one block, so its positions are counted once.
   ``intergenic_RNA`` is read on the plus strand too, as the introns are (taken 2026-12-16).

The repeats of a list file are found with the query ``eti`` itself builds when it masks an
alignment (``ensembl_tui._annotation._select_records_sql`` on ``repeat_view``): a name of the list
selects every repeat whose ``repeat_type`` contains it, ignoring case. A name that is a gene biotype
of the install is not looked up among the repeats: it selects the genes of exactly that biotype
(``gene_attr``, case included) and masks each from its start to its stop. Only the Human annotation
is read, while the extraction masks every species from its own. Every interval is 0-based and
half-open, ``[start, stop)``, in plus-strand genome coordinates, as stored by ``eti install``.

Stretches of ``N`` are not removed here, because no sequence is read: they are cut out of the
blocks when the trinucleotides are counted.

Print the size of every region and the estimate of the strand-0 overlap with::

    python -m estimating_ud.triplet_coords              # chromosomes 1-22 and X
    python -m estimating_ud.triplet_coords --chrm 22    # one chromosome
"""

from __future__ import annotations

from pathlib import Path
from typing import Callable, Iterable, NamedTuple, Sequence

from estimating_ud.genic_coords import (
    Gene,
    Interval,
    build_partition,
    genes_from_connection,
    intersect,
    merge,
    overlaps_between,
    subtract,
    total,
)
from estimating_ud.intergenic_coords import PROXIMAL_DISTANCE, build_intergenic, check_partition
from estimating_ud.rna_coords import RNA_BIOTYPES, build_intergenic_rna, genes_with_all_exons

REGIONS = (
    "cds",
    "utr5",
    "utr3",
    "introns",
    "intronsAR",
    "proximal5IG",
    "proximal3IG",
    "distalIG",
    "intergenic_RNA",
    "intergenicAR",
    "other",
)
STRANDED_REGIONS = ("cds", "utr5", "utr3")  # read in the direction of their gene (decision 4)

ALL_REPEATS = "allAR_1column.txt"
RNA_AND_REPEATS = "RNA_allAR_1column.txt"
EXONS_AND_REPEATS = "exons_allAR_1column.txt"
FOCAL_REPEATS = "focalAR_1column.txt"
# the list file each region was extracted with; cds was extracted with none
MASK_LIST = {
    "utr5": ALL_REPEATS,
    "utr3": ALL_REPEATS,
    "introns": EXONS_AND_REPEATS,
    "intronsAR": FOCAL_REPEATS,
    "proximal5IG": RNA_AND_REPEATS,
    "proximal3IG": RNA_AND_REPEATS,
    "distalIG": RNA_AND_REPEATS,
    "intergenic_RNA": ALL_REPEATS,
    "intergenicAR": FOCAL_REPEATS,
}
MASK_LISTS = (ALL_REPEATS, RNA_AND_REPEATS, EXONS_AND_REPEATS, FOCAL_REPEATS)
# names of a list that eti looks up among the genes, not among the repeats. The intron list must
# hold exactly ``mrna`` and ``cds`` (the introns of the partition already exclude canonical exons
# and CDS). The RNA list must hold, of the gene biotypes of the Human install, exactly the ten the
# intergenic RNA class is made of: a biotype more would be masked out of the three intergenic
# regions and fall into ``other``, a biotype less would be in two regions. The other lists must hold none,
# because no rule above removes gene features from their regions.
GENE_NAMES = {
    ALL_REPEATS: frozenset(),
    RNA_AND_REPEATS: frozenset(RNA_BIOTYPES),
    EXONS_AND_REPEATS: frozenset({"mrna", "cds"}),
    FOCAL_REPEATS: frozenset(),
}


class Block(NamedTuple):
    """``[start, stop)`` on the plus strand, and the strand its sequence is to be read on."""

    start: int
    stop: int
    strand: int = 1

    @property
    def length(self) -> int:
        return self.stop - self.start


class RnaMask(NamedTuple):
    """The RNA genes of one chromosome, as the extraction sees them. Each field is a list of intervals.

    ``gene_spans`` is what the RNA list masks in the three intergenic regions; the two other fields
    are the intergenic RNA class of :mod:`estimating_ud.rna_coords`. :func:`build_blocks` refuses
    them unless they are the same positions between the protein-coding genes.
    """

    gene_spans: Sequence[Interval]  # every gene of the RNA biotypes, from its start to its stop
    intergenic_rna: Sequence[Interval]  # the table of the class, repeats not yet removed
    removed: Sequence[Interval]  # exons of genes of other biotypes cut out of the table: in no class


# ---------------------------------------------------------------- the repeats of a list file


def read_mask_list(path: Path) -> list[str]:
    """Names in a ``--mask`` / ``--mask_shadow`` list file, read as ``eti`` reads it: one per line, stripped."""
    names = [line.strip() for line in Path(path).read_text().splitlines()]
    if not names or "" in names:
        msg = f"{path} is empty or holds an empty line; an empty name does not select a repeat type"
        raise ValueError(msg)
    return names


def split_mask_names(names: Iterable[str], gene_biotypes: Iterable[str] = ()) -> tuple[list[str], list[str]]:
    """(names ``eti`` looks up among the genes, names it looks up among the repeats).

    The rule is the one of ``ensembl_tui._annotation.Annotations.get_features_matching``: a name that
    is a gene biotype of the install, or one of the biotypes derived from a transcript (``cds``,
    ``mrna``, ...), goes to the genes; every other name goes to the repeats.
    """
    from ensembl_tui._annotation import is_derived_biotype

    gene_biotypes = set(gene_biotypes)
    gene_names, repeat_names = [], []
    for name in names:
        (gene_names if name in gene_biotypes or is_derived_biotype(name) else repeat_names).append(name)
    return gene_names, repeat_names


def repeat_intervals(conn, seqid: str, names: Iterable[str]) -> list[Interval]:
    """Merged positions, on one chromosome, of the repeats ``eti`` selects for ``names``.

    ``conn`` is a duckdb connection holding ``repeat_view`` (``Annotations.repeats.conn``).
    """
    from ensembl_tui._annotation import _select_records_sql

    found: list[Interval] = []
    for name in names:
        sql = _select_records_sql(
            table_name="repeat_view",
            equals_conds={"seqid": str(seqid)},
            like_conds={"repeat_type": name},
            columns=("start", "stop"),
        )
        found.extend(conn.sql(sql).fetchall())
    return merge(found)


def gene_span_intervals(conn, seqid: str, biotypes: Iterable[str]) -> list[Interval]:
    """Merged spans, on one chromosome, of the genes ``eti`` masks for the gene biotype names ``biotypes``.

    ``conn`` is a duckdb connection holding ``gene_attr`` (``Annotations.genes.conn``). A biotype is
    matched exactly, and a gene is masked from its start to its stop, introns included
    (``ensembl_tui._annotation.gene_from_gene_record``).
    """
    from ensembl_tui._annotation import _select_records_sql

    found: list[Interval] = []
    for biotype in biotypes:
        sql = _select_records_sql(
            table_name="gene_attr",
            equals_conds={"seqid": str(seqid), "biotype": biotype},
            columns=("start", "stop"),
        )
        found.extend((min(int(start), int(stop)), max(int(start), int(stop))) for start, stop in conn.sql(sql).fetchall())
    return merge(found)


def load_repeats(
    conn,
    seqid: str,
    list_dir: Path,
    gene_biotypes: Iterable[str] = (),
) -> dict[str, list[Interval]]:
    """Repeat positions of one chromosome under each of the four list files in ``list_dir``.

    ``gene_biotypes`` are the gene biotypes of the install (``Annotations.biotypes.distinct``): they
    decide which names of a list ``eti`` looks up among the genes. Refuses a list whose gene names
    are not the ones the region rules assume (:data:`GENE_NAMES`); a gene biotype is compared with
    its case, as ``eti`` matches it, and ``cds`` and ``mrna`` without. Refuses the RNA list unless
    it selects the repeats of ``allAR_1column.txt``: the intergenic RNA class is extracted with that
    list, so a repeat masked in the three intergenic regions only would fall into ``other``.
    """
    from ensembl_tui._annotation import is_derived_biotype

    gene_biotypes = set(gene_biotypes)
    by_name: dict[str, list[Interval]] = {}  # the lists share most names; query each once
    repeats = {}
    for filename in MASK_LISTS:
        path = Path(list_dir) / filename
        gene_names, repeat_names = split_mask_names(read_mask_list(path), gene_biotypes)
        if {name.lower() if is_derived_biotype(name) else name for name in gene_names} != GENE_NAMES[filename]:
            msg = (
                f"{path} names the gene features {sorted(gene_names)}, but the regions extracted with "
                f"it are built assuming {sorted(GENE_NAMES[filename])}"
            )
            raise ValueError(msg)
        for name in repeat_names:
            if name not in by_name:
                by_name[name] = repeat_intervals(conn, seqid, [name])
        repeats[filename] = merge(interval for name in repeat_names for interval in by_name[name])
    if repeats[RNA_AND_REPEATS] != repeats[ALL_REPEATS]:
        differ = total(subtract(repeats[RNA_AND_REPEATS], repeats[ALL_REPEATS])) + total(
            subtract(repeats[ALL_REPEATS], repeats[RNA_AND_REPEATS])
        )
        msg = (
            f"{Path(list_dir) / RNA_AND_REPEATS} selects other repeats than {ALL_REPEATS} on chromosome "
            f"{seqid} ({differ} positions differ); the three intergenic regions and the intergenic RNA "
            "class would not be masked alike"
        )
        raise ValueError(msg)
    return repeats


def load_rna(conn, seqid: str, genes: Iterable[Gene]) -> RnaMask:
    """The RNA genes of one chromosome: what the RNA list masks, and the intergenic RNA class.

    ``conn`` holds ``gene_attr`` and ``transcript_attr`` and ``genes`` are the protein-coding genes of
    the chromosome. The gene spans are read as ``eti`` reads them (:func:`gene_span_intervals`); the
    class is built by :func:`estimating_ud.rna_coords.build_intergenic_rna`, as for ``ud rna-coords``.
    """
    part = build_intergenic_rna(genes_with_all_exons(conn, seqid), build_partition(genes).genes_merged)
    return RnaMask(gene_span_intervals(conn, seqid, RNA_BIOTYPES), part.intergenic_rna, part.removed)


# ---------------------------------------------------------------- one chromosome


def stranded_blocks(intervals: Sequence[Interval], plus: Sequence[Interval], minus: Sequence[Interval]) -> list[Block]:
    """Cut ``intervals`` where the strand of the genes that contribute them changes.

    ``plus`` and ``minus`` are where plus-strand and minus-strand genes put this region; all three
    must already be merged. A position only plus-strand genes contribute gets strand 1, only
    minus-strand genes -1, and genes of both strands 0.
    """
    both = intersect(plus, minus)
    blocks = [Block(start, stop, 1) for start, stop in intersect(intervals, subtract(plus, both))]
    blocks += [Block(start, stop, -1) for start, stop in intersect(intervals, subtract(minus, both))]
    blocks += [Block(start, stop, 0) for start, stop in intersect(intervals, both)]
    if sum(block.length for block in blocks) != total(intervals):
        msg = "some positions of a stranded region come from no gene of either strand"
        raise RuntimeError(msg)
    return sorted(blocks)


def build_blocks(
    genes: Iterable[Gene],
    chrom_length: int,
    repeats: dict[str, Sequence[Interval]],
    rna: RnaMask,
    distance: int = PROXIMAL_DISTANCE,
) -> dict[str, list[Block]]:
    """Blocks of every region of one chromosome, sorted by position.

    ``genes`` are the protein-coding genes of the chromosome, ``repeats`` the repeat positions
    under each list file (:func:`load_repeats`) and ``rna`` its RNA genes (:func:`load_rna`). ``rna``
    has no default: blocks built without it would be those of the extraction before 2026-12-14.
    The blocks are checked with :func:`check_blocks` before they are returned: the regions share no
    position and together are the whole chromosome.
    """
    genes = list(genes)
    part = build_partition(genes)
    shared = overlaps_between(part.classes())
    if shared:
        msg = f"genic classes overlap: {shared}"
        raise RuntimeError(msg)
    inter = build_intergenic(genes, chrom_length, distance)
    check_partition(inter)
    intergenic = {name: merge(intervals) for name, intervals in inter.classes().items()}
    all_intergenic = merge(inter.intergenic)
    masked = {region: merge(repeats[filename]) for region, filename in MASK_LIST.items()}

    # What the RNA list masks between the protein-coding genes must be the intergenic RNA class and
    # the exons cut out of it, or a position would leave the three regions for ``other`` unseen.
    rna_spans = intersect(all_intergenic, merge(rna.gene_spans))
    rna_table, rna_removed = merge(rna.intergenic_rna), merge(rna.removed)
    rna_class = merge([*rna_table, *rna_removed])
    differ = total(subtract(rna_spans, rna_class)) + total(subtract(rna_class, rna_spans))
    if differ or total(intersect(rna_table, rna_removed)):
        msg = (
            f"the RNA genes span {total(rna_spans)} intergenic positions, the intergenic RNA table and "
            f"the exons removed from it hold {total(rna_table)} and {total(rna_removed)}; "
            f"{differ} positions are in one and not in the other"
        )
        raise RuntimeError(msg)

    cds_plus = merge(iv for gene in genes if gene.strand == 1 for iv in gene.cds)
    cds_minus = merge(iv for gene in genes if gene.strand == -1 for iv in gene.cds)
    blocks = {
        "cds": stranded_blocks(part.cds, cds_plus, cds_minus),
        "utr5": stranded_blocks(subtract(part.utr5, masked["utr5"]), part.utr5_plus, part.utr5_minus),
        "utr3": stranded_blocks(subtract(part.utr3, masked["utr3"]), part.utr3_plus, part.utr3_minus),
    }
    unstranded = {
        "introns": subtract(part.introns, masked["introns"]),
        "intronsAR": intersect(part.introns, masked["intronsAR"]),
        "proximal5IG": subtract(subtract(intergenic["proximal5"], masked["proximal5IG"]), rna_spans),
        "proximal3IG": subtract(subtract(intergenic["proximal3"], masked["proximal3IG"]), rna_spans),
        "distalIG": subtract(subtract(intergenic["distal"], masked["distalIG"]), rna_spans),
        "intergenic_RNA": subtract(rna_table, masked["intergenic_RNA"]),
        "intergenicAR": intersect(all_intergenic, masked["intergenicAR"]),
    }
    assigned = merge(
        [(block.start, block.stop) for region in blocks.values() for block in region]
        + [interval for region in unstranded.values() for interval in region]
    )
    unstranded["other"] = subtract([(0, chrom_length)], assigned)
    blocks.update({region: [Block(start, stop, 1) for start, stop in intervals] for region, intervals in unstranded.items()})
    blocks = {region: blocks[region] for region in REGIONS}
    check_blocks(blocks, chrom_length)
    return blocks


def check_blocks(blocks: dict[str, Sequence[Block]], chrom_length: int) -> None:
    """Raise unless the blocks of all regions divide the chromosome: no shared position, none left out."""
    problems = []
    for region, region_blocks in blocks.items():
        allowed = (1, -1, 0) if region in STRANDED_REGIONS else (1,)
        bad = sum(block.stop <= block.start or block.start < 0 or block.stop > chrom_length for block in region_blocks)
        if bad:
            problems.append(f"{bad} blocks of {region} are empty, inverted or outside the chromosome")
        if any(block.strand not in allowed for block in region_blocks):
            problems.append(f"{region} has a block with a strand other than {allowed}")
        if list(region_blocks) != sorted(region_blocks):
            problems.append(f"the blocks of {region} are not sorted")
    shared = overlaps_between({region: [(b.start, b.stop) for b in region_blocks] for region, region_blocks in blocks.items()})
    if shared:
        problems.append(f"regions share positions: {shared}")
    covered = sum(block.length for region_blocks in blocks.values() for block in region_blocks)
    if covered != chrom_length:
        problems.append(f"the blocks hold {covered} positions, the chromosome {chrom_length}")
    if problems:
        raise RuntimeError("; ".join(problems))


def region_sizes(blocks: dict[str, Sequence[Block]]) -> dict[str, tuple[int, int]]:
    """(number of blocks, number of bases) of every region."""
    return {region: (len(region_blocks), sum(b.length for b in region_blocks)) for region, region_blocks in blocks.items()}


def strand_sizes(blocks: dict[str, Sequence[Block]]) -> dict[str, dict[int, tuple[int, int]]]:
    """(number of blocks, number of bases) for each strand value of cds, utr5 and utr3."""
    out = {}
    for region in STRANDED_REGIONS:
        out[region] = {
            strand: (
                sum(b.strand == strand for b in blocks[region]),
                sum(b.length for b in blocks[region] if b.strand == strand),
            )
            for strand in (1, -1, 0)
        }
    return out


# ---------------------------------------------------------------- reading the install


def open_install(install: Path, species: str = "human"):
    """(annotations, genome name, installed config) for one species of an eti install."""
    from ensembl_tui import _config as eti_config
    from ensembl_tui import _genome as eti_genome

    config = eti_config.read_installed_cfg(install)
    genome_name = config.species_map.get_genome_name(species)
    annot = eti_genome.load_annotations_for_species(path=config.installed_genome(species=genome_name))
    return annot, genome_name, config


def open_sequence_sizes(config, genome_name: str) -> Callable[[str], tuple[int, int]]:
    """Function giving (length, number of bases that are not A, C, G or T) of a chromosome.

    Used only for the report: the first number is the chromosome length the blocks must add up to,
    the second what has to be left out of the genome size. The store is opened read-only.
    """
    import cogent3_h5seqs
    from ensembl_tui import _genome as eti_genome

    path = Path(config.installed_genome(species=genome_name)) / eti_genome.SEQ_STORE_NAME
    store = cogent3_h5seqs.load_seqs_data_unaligned(path, mode="r")

    def sizes(seqid: str) -> tuple[int, int]:
        seq = store.get_seq_str(seqid=str(seqid))
        return len(seq), len(seq) - sum(seq.count(base) for base in "ACGT")

    return sizes


def chromosome_blocks(
    annot,
    seqid: str,
    chrom_length: int,
    list_dir: Path,
    distance: int = PROXIMAL_DISTANCE,
) -> dict[str, list[Block]]:
    """Blocks of every region of one chromosome of the install.

    ``annot`` is the annotation of the Human genome (:func:`open_install`) and ``list_dir`` the
    folder holding the four ``*_1column.txt`` list files of :data:`MASK_LISTS` (the data root).
    """
    genes = genes_from_connection(annot.genes.conn, seqid)  # protein-coding genes only
    if not genes:
        msg = f"no protein-coding genes found on chromosome {seqid!r}"
        raise ValueError(msg)
    repeats = load_repeats(annot.repeats.conn, seqid, list_dir, annot.biotypes.distinct)
    try:
        rna = load_rna(annot.genes.conn, seqid, genes)
        return build_blocks(genes, chrom_length, repeats, rna, distance)
    except (ValueError, RuntimeError) as error:
        msg = f"chromosome {seqid}: refusing to return blocks: {error}"
        raise type(error)(msg) from error


# ---------------------------------------------------------------- the report


def strand0_lines(
    strands: dict[str, dict[int, tuple[int, int]]],
    genome_bases: int,
) -> list[str]:
    """The strand-0 overlap of cds, utr5 and utr3 as text: blocks, bases, share of the region and of the genome.

    ``strands`` is :func:`strand_sizes` (summed over chromosomes) and ``genome_bases`` the number of
    A, C, G and T in those chromosomes.
    """
    lines = ["strand-0 blocks (genes of both strands overlap in the same region):"]
    all_blocks = all_bases = 0
    for region, by_strand in strands.items():
        n_blocks, bases = by_strand[0]
        region_bases = sum(size for _, size in by_strand.values())
        all_blocks, all_bases = all_blocks + n_blocks, all_bases + bases
        share = 100 * bases / region_bases if region_bases else 0.0
        lines.append(
            f"  {region}: {n_blocks} blocks, {bases} bases, {share:.4f}% of {region} "
            f"({region_bases} bases), {100 * bases / genome_bases:.6f}% of the genome"
        )
    lines.append(
        f"  total: {all_blocks} blocks, {all_bases} bases, "
        f"{100 * all_bases / genome_bases:.6f}% of the genome ({genome_bases} A, C, G and T)"
    )
    return lines


def run(
    data_root: Path,
    chromosomes: Iterable[str],
    proximal_distance: int = PROXIMAL_DISTANCE,
    report=print,
) -> dict:
    """Build the blocks of every chromosome in ``chromosomes`` and report their sizes.

    Returns the sums over the chromosomes: ``regions`` (blocks and bases per region), ``strands``
    (blocks and bases per strand of cds, utr5 and utr3), ``length`` and ``unknown`` (bases that are
    not A, C, G or T). The blocks themselves are not kept, and nothing is written to disk.
    """
    data_root = Path(data_root)
    annot, genome_name, config = open_install(data_root / "install")
    sizes_of = open_sequence_sizes(config, genome_name)
    totals = {region: [0, 0] for region in REGIONS}
    strands = {region: {strand: [0, 0] for strand in (1, -1, 0)} for region in STRANDED_REGIONS}
    genome_length = genome_unknown = 0
    for seqid in (str(seqid) for seqid in chromosomes):
        length, unknown = sizes_of(seqid)
        blocks = chromosome_blocks(annot, seqid, length, data_root, proximal_distance)
        genome_length, genome_unknown = genome_length + length, genome_unknown + unknown
        sizes = region_sizes(blocks)
        for region, (n_blocks, bases) in sizes.items():
            totals[region][0] += n_blocks
            totals[region][1] += bases
        for region, by_strand in strand_sizes(blocks).items():
            for strand, (n_blocks, bases) in by_strand.items():
                strands[region][strand][0] += n_blocks
                strands[region][strand][1] += bases
        report(
            f"chromosome {seqid}: length {length}, not A/C/G/T {unknown}, "
            + ", ".join(f"{region} {bases} in {n_blocks}" for region, (n_blocks, bases) in sizes.items())
        )
    report(
        f"total: length {genome_length}, not A/C/G/T {genome_unknown}, "
        + ", ".join(f"{region} {bases} in {n_blocks}" for region, (n_blocks, bases) in totals.items())
    )
    summary = {
        "regions": {region: tuple(size) for region, size in totals.items()},
        "strands": {region: {strand: tuple(size) for strand, size in by_strand.items()} for region, by_strand in strands.items()},
        "length": genome_length,
        "unknown": genome_unknown,
    }
    for line in strand0_lines(summary["strands"], genome_length - genome_unknown):
        report(line)
    return summary


def main(argv: Sequence[str] | None = None) -> int:
    import argparse

    from estimating_ud.config import data_root
    from estimating_ud.regions import CHROMOSOMES_NO_Y

    parser = argparse.ArgumentParser(
        prog="python -m estimating_ud.triplet_coords",
        description="Split chromosomes into blocks per region and print the region sizes and the strand-0 overlap.",
    )
    parser.add_argument("--chrm", action="append", help="chromosome; repeat for several (default: 1-22 and X)")
    parser.add_argument("--data-root", default=None, help="alignment download root (default: DATA_HUMCHIMPORANGOR114)")
    parser.add_argument("--proximal-distance", type=int, default=PROXIMAL_DISTANCE,
                        help=f"bases next to a gene that count as proximal (default: {PROXIMAL_DISTANCE})")
    args = parser.parse_args(argv)

    run(data_root(args.data_root), args.chrm or CHROMOSOMES_NO_Y, args.proximal_distance,
        report=lambda line: print(line, flush=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
