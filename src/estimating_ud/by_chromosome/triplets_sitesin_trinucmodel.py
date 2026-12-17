"""Count the Human trinucleotides of the positions the trinucleotide model was fitted on.

U_T on the sites in the trinucleotide model (docs/by_chromosome/human_seqtodo_plan.md, chunk 6). For one
chromosome and each of the nine regions that have a constraint, the columns of its filtered
trinucleotide alignment are found on the Human genome as blocks
(:mod:`estimating_ud.blocks_sitesin_trinucmodel`), and the Human trinucleotides of the blocks are
counted with a window that stays inside each block.

**Every region but cds** is read from what stage 3 wrote for the gap flank ``flank``: the filtered
alignment ``trinucleotide_filtered_gapflank_<x>bpomitted.fa``, its alnstat file and its stretches
table. The raw fragments are not opened. Nothing is counted unless

- the three sequences of the alignment have the length the alnstat file says;
- the stretches follow one another from the first column of the alignment to its last, each a
  whole number of trinucleotides with coordinates on the genome;
- the Human bases of every stretch, as the alignment holds them, are the reference genome at the
  coordinates of the stretch (the reverse complement for a record written on the minus strand).

The fit of stage 4 is made from the same file; that the three species of the file are the columns
stage 3 kept is checked there, by :func:`estimating_ud.flank_filter.filter_block`.

**cds** has no ``eti`` alignment and no gap flank: every gene is aligned again as stage 1 aligns it
(``align_cds.gene_alignment_app``) and the kept columns, in the three species and in the order of
the data store, must be ``cds/chrm<chr>/trinucleotide_filtered.fa`` exactly. A cds block is cut at
the exon junctions of its gene, which needs the gene to be the one of the annotation: a gene whose
Human record is not its annotated coding sequence stops the stage. Genes whose Human coding sequence
is not a multiple of three bases long enter the comparison with the filtered file and are then left
out of the counts (decision 19).

On the first difference the stage stops and writes no table. The table has one row per region, in
the order of ``blocks_sitesin_trinucmodel.REGIONS``:

    Region, Chromosome, n_fragments, n_blocks, length, aln_length, n_triplets, AAA, AAC, ..., TTT

``n_fragments`` is the number of fragments (genes for cds) with at least one block, ``n_blocks`` the
number of pieces counted (blocks after the cuts at exon junctions and strand changes), ``length``
their bases and ``n_triplets`` the windows counted. ``aln_length`` is the number of columns of the
filtered alignment the row was counted on: ``length`` for every region but cds, where it is more by
the bases of the decision 19 genes. ``ud mutability`` compares it with the alnstat file of the
alignment in the store, so a count of an alignment that has since been written again is refused.
A position that the constraint data holds twice is counted twice (decision 13); the report says how
many there are.
"""

from __future__ import annotations

import csv
import itertools
from pathlib import Path
from typing import Callable, NamedTuple

import numpy

from estimating_ud import blocks_sitesin_trinucmodel as bk
from estimating_ud import triplet_coords, triplet_counts
from estimating_ud.genic_coords import Gene, build_partition, genes_from_connection
from estimating_ud.regions import (
    alnstat_path,
    check_flank,
    filtered_fasta,
    human_triplets_sitesin_trinucmodel_csv,
    raw_dir,
    read_alnstat,
    stretches_csv,
)
from estimating_ud.by_chromosome._common import open_fasta_store

SUBMODEL = "trinuc"
HEADER = ("Region", "Chromosome", "n_fragments", "n_blocks", "length", "aln_length", "n_triplets", *triplet_counts.TRINUCLEOTIDES)


class Reference(NamedTuple):
    """What the install says about one chromosome."""

    genes: list[Gene]  # protein-coding genes
    genome: numpy.ndarray  # the chromosome on the plus strand, as triplet_counts.encode codes


def load_reference(data_root: Path, chrm: str) -> Reference:
    annot, genome_name, config = triplet_coords.open_install(Path(data_root) / "install")
    genome = triplet_counts.open_sequences(config, genome_name)(chrm)
    genes = genes_from_connection(annot.genes.conn, chrm)
    if not genes:
        msg = f"no protein-coding genes found on chromosome {chrm!r}"
        raise ValueError(msg)
    return Reference(genes, genome)


def utr_strands(genes: list[Gene]) -> dict[str, bk.StrandMap]:
    """The strand of every utr5 and utr3 position, decided position by position as in decision 4.

    The stretches are those of ``triplet_coords.build_blocks`` before the repeats are taken out;
    a repeat is masked in the fragments and so is in no block.
    """
    part = build_partition(genes)
    return {
        "utr5": bk.StrandMap(triplet_coords.stranded_blocks(part.utr5, part.utr5_plus, part.utr5_minus)),
        "utr3": bk.StrandMap(triplet_coords.stranded_blocks(part.utr3, part.utr3_plus, part.utr3_minus)),
    }


def fragment_members(folder: Path) -> list:
    """The genes of the raw cds folder in the order of the data store, the order stage 1 concatenates in."""
    return list(open_fasta_store(folder)[:])


def _open_filtered(data_root: Path, region: str, chrm: str, flank: int | None = None) -> bk.FilteredAlignment:
    path = filtered_fasta(data_root, region, chrm, SUBMODEL, flank)
    if not path.is_file():
        msg = f"{path} is missing: the filtered alignment of {region} must exist before its blocks can be found"
        raise FileNotFoundError(msg)
    return bk.FilteredAlignment(path, region)


def _finish(filtered: bk.FilteredAlignment, data_root: Path, region: str, chrm: str) -> None:
    filtered.finish(read_alnstat(alnstat_path(data_root, region, chrm, SUBMODEL)))


def count_noncds(
    region: str, chrm: str, data_root: Path, flank: int, genome: numpy.ndarray, strands: bk.StrandMap | None, report
) -> bk.RegionBlocks:
    """The stretches stage 3 kept of one non-cds region, checked against the genome and counted."""
    filtered = _open_filtered(data_root, region, chrm, flank)
    table = stretches_csv(data_root, region, chrm, SUBMODEL, flank)
    stated = alnstat_path(data_root, region, chrm, SUBMODEL, flank)
    for path in (table, stated):
        if not path.is_file():
            msg = (
                f"{path} is missing: stage 3 writes it beside {filtered.path.name} "
                f"(ud filter-noncds --chrm {chrm} --submodel {SUBMODEL} --gap-flank {flank})"
            )
            raise FileNotFoundError(msg)
    if read_alnstat(stated) != filtered.length:
        msg = f"{region}: {filtered.path} holds {filtered.length} columns, its alnstat file says {read_alnstat(stated)}"
        raise bk.BlocksError(msg)
    stretches = bk.read_stretches(table, filtered.length)
    human = triplet_counts.encode(filtered.seqs["Human"])
    if (human == triplet_counts.UNKNOWN).any():
        msg = f"{region}: the Human sequence of {filtered.path} holds characters that are not A, C, G or T"
        raise bk.BlocksError(msg)
    counts = bk.RegionBlocks(len(genome))
    for fragment, rows in itertools.groupby(stretches, key=lambda stretch: stretch.fragment):
        pieces = []
        for stretch in rows:
            written = human[stretch.aln_start : stretch.aln_stop]
            try:
                bk.check_on_genome(written, stretch, genome)
                pieces += bk.stretch_pieces(written, stretch, strands)
            except bk.BlocksError as error:
                msg = f"{region}: {fragment}: {error}"
                raise bk.BlocksError(msg) from error
        counts.add(pieces)
    counts.aln_length = filtered.length
    report(f"{region}: {len(stretches)} stretches of {counts.n_fragments} fragments, {filtered.length} columns of {filtered.path.name}")
    return counts


def count_cds(chrm: str, data_root: Path, reference: Reference, report) -> bk.RegionBlocks:
    """The blocks of the codon alignment of every gene, checked against the filtered cds alignment and counted."""
    # imported here, and from the stage: it pins the numpy error state progressive_align needs
    from estimating_ud.by_chromosome import align_cds

    region = "cds"
    folder = raw_dir(data_root, region, chrm)
    filtered = _open_filtered(data_root, region, chrm)
    counts = bk.RegionBlocks(len(reference.genome))
    by_id = {gene.stable_id: gene for gene in reference.genes}
    app = align_cds.gene_alignment_app()
    n_files = n_aligned = 0
    not_placed: list[str] = []  # genes with blocks whose exon junctions cannot be placed
    left_out: list[tuple[str, int, int]] = []  # decision 19: (gene, coding length, bases in its blocks)
    for member in fragment_members(folder):
        n_files += 1
        aligned = app(member)
        if not aligned:
            continue  # not one-to-one, or the alignment failed: stage 1 dropped it too
        n_aligned += 1
        path = folder / member.unique_id
        name = path.stem
        seqs = {species: seq.upper().encode("ascii") for species, seq in aligned.to_dict().items()}
        blocks = bk.good_triplet_blocks([seqs[species] for species in bk.NAMES])
        if not blocks:
            continue
        filtered.take(path.name, {species: bk.kept_columns(seqs[species], blocks) for species in bk.NAMES})

        found = bk.one_to_one(bk.read_fasta(path), bk.CDS_SEPARATOR)
        if found is None:
            msg = f"cds: {path.name} was aligned but does not hold one record of each species"
            raise bk.BlocksError(msg)
        raw_human = found["Human"][1]
        if len(raw_human) % 3:
            left_out.append((name, len(raw_human), sum(stop - start for start, stop in blocks)))
            continue
        gene = by_id.get(name)
        if gene is None:
            not_placed.append(f"{name} (not a protein-coding gene of chromosome {chrm} in the annotation)")
            continue
        coding = bk.coding_sequence(gene, reference.genome)
        if not numpy.array_equal(triplet_counts.encode(raw_human), coding):
            not_placed.append(f"{name} (its Human record of {len(raw_human)} bases is not its annotated coding sequence of {len(coding)})")
            continue
        if not raw_human.startswith(seqs["Human"].replace(b"-", b"")):
            not_placed.append(f"{name} (the aligned Human sequence is not the start of its record)")
            continue
        counts.add(bk.cds_pieces(seqs["Human"], gene, blocks))
    _finish(filtered, data_root, region, chrm)
    counts.aln_length = filtered.length
    report(f"cds: {n_files} genes, {n_aligned} aligned, {counts.n_fragments} counted")
    for name, coding_length, bases in left_out:
        report(f"cds: {name} left out (decision 19): Human coding length {coding_length}, not a multiple of three; {bases} bases in its blocks")
    if left_out:
        report(f"cds: {len(left_out)} genes left out, {sum(bases for _, _, bases in left_out)} bases; the cds length is below that of the filtered alignment by this much")
    if not_placed:
        msg = "cds: the exon junctions of these genes cannot be placed: " + "; ".join(not_placed)
        raise bk.BlocksError(msg)
    return counts


def write_table(path: Path, chrm: str, counts: dict[str, bk.RegionBlocks]) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(HEADER)
        for region, count in counts.items():
            row = (region, chrm, count.n_fragments, count.n_blocks, count.length, count.aln_length, count.n_triplets)
            writer.writerow((*row, *(int(n) for n in count.table)))


def run(
    chrm: str, data_root: Path, flank: int, regions=tuple(bk.REGIONS), report: Callable[[str], None] | None = None
) -> Path:
    """Write ``<data root>/human_triplets_sitesin_trinucmodel_gapflank_<x>bpomitted/chrm<chr>.csv``; return its path.

    ``flank`` is the gap flank of stage 3: it names the alignments and stretches tables read for the
    non-cds regions and the folder written; it has no default. ``report`` is called with one line
    per thing worth knowing (stretches used, genes left out, positions held twice). Raises, and
    writes nothing, if the stretches of a region are not its filtered alignment or not the genome,
    if the cds blocks are not the filtered cds alignment, or if a cds gene cannot be placed on the
    genome. A table of this chromosome written by an earlier run is removed first, so a run that
    stops never leaves one behind for ``ud mutability`` to read.
    """
    data_root = Path(data_root)
    check_flank(flank)
    report = report or (lambda line: None)
    path = human_triplets_sitesin_trinucmodel_csv(data_root, chrm, flank)
    path.unlink(missing_ok=True)
    reference = load_reference(data_root, chrm)
    strands = utr_strands(reference.genes)
    counts: dict[str, bk.RegionBlocks] = {}
    for region in regions:
        try:
            if region == "cds":
                count = count_cds(chrm, data_root, reference, report)
            else:
                count = count_noncds(region, chrm, data_root, flank, reference.genome, strands.get(region), report)
        except bk.BlocksError as error:
            msg = f"chromosome {chrm}: no table written: {error}"
            raise bk.BlocksError(msg) from error
        distinct, twice = count.held_twice()
        count.held = None  # one array of the chromosome length per region: free it
        report(
            f"{region}: {count.n_blocks} blocks, {count.length} bases, {count.n_triplets} trinucleotides; "
            f"{distinct} distinct positions, {twice} held by more than one block ({count.length - distinct} bases counted again)"
        )
        counts[region] = count
    write_table(path, chrm, counts)
    return path
