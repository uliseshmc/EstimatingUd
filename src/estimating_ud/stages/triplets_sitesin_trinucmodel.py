"""Count the Human trinucleotides of the positions the trinucleotide model was fitted on.

U_T on the sites in the trinucleotide model (docs/human_seqtodo_plan.md, chunk 6). For one
chromosome and each of the eight regions that have a constraint, the raw fragments of
``<region>/alldata_chrm<chr>/`` are read again, the columns that stage 1 or stage 3 kept of them
are found as blocks (:mod:`estimating_ud.blocks_sitesin_trinucmodel`), and the Human trinucleotides
of the blocks are counted with a window that stays inside each block.

Nothing is counted until the blocks have been compared with the filtered alignment: the kept
columns of every fragment, in the three species and in the order of the data store, must be the
next stretch of ``<region>/chrm<chr>/trinucleotide_filtered.fa``, and together the whole file. On
the first difference the stage stops and writes no table.

cds has no ``eti`` alignment: every gene is aligned again as stage 1 aligns it
(``align_cds.gene_alignment_app``). A cds block is cut at the exon junctions of its gene, which
needs the gene to be the one of the annotation: a gene whose Human record is not its annotated
coding sequence stops the stage. Genes whose Human coding sequence is not a multiple of three bases
long enter the comparison with the filtered file and are then left out of the counts (decision 19).

The table has one row per region, in the order of ``blocks_sitesin_trinucmodel.REGIONS``:

    Region, Chromosome, n_fragments, n_blocks, length, n_triplets, AAA, AAC, ..., TTT

``n_fragments`` is the number of fragments (genes for cds) with at least one block, ``n_blocks`` the
number of pieces counted (blocks after the cuts at exon junctions and strand changes), ``length``
their bases and ``n_triplets`` the windows counted. A position that the constraint data holds twice
is counted twice (decision 13); the report says how many there are.
"""

from __future__ import annotations

import csv
from pathlib import Path
from typing import Callable, NamedTuple

import numpy

from estimating_ud import blocks_sitesin_trinucmodel as bk
from estimating_ud import triplet_coords, triplet_counts
from estimating_ud.genic_coords import Gene, build_partition, genes_from_connection
from estimating_ud.regions import (
    alnstat_path,
    check_coordinate_named,
    filtered_fasta,
    human_triplets_sitesin_trinucmodel_csv,
    raw_dir,
    read_alnstat,
)
from estimating_ud.stages._common import open_fasta_store

SUBMODEL = "trinuc"
HEADER = ("Region", "Chromosome", "n_fragments", "n_blocks", "length", "n_triplets", *triplet_counts.TRINUCLEOTIDES)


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
    """The fragments of a raw folder in the order of the data store, the order stages 1 and 3 concatenate in."""
    return list(open_fasta_store(folder)[:])


def _open_filtered(data_root: Path, region: str, chrm: str) -> bk.FilteredAlignment:
    path = filtered_fasta(data_root, region, chrm, SUBMODEL)
    if not path.is_file():
        msg = f"{path} is missing: the filtered alignment of {region} must exist before its blocks can be found"
        raise FileNotFoundError(msg)
    return bk.FilteredAlignment(path, region)


def _finish(filtered: bk.FilteredAlignment, data_root: Path, region: str, chrm: str) -> None:
    filtered.finish(read_alnstat(alnstat_path(data_root, region, chrm, SUBMODEL)))


def count_noncds(region: str, chrm: str, data_root: Path, chrom_length: int, strands: bk.StrandMap | None, report) -> bk.RegionBlocks:
    """The blocks of one non-cds region, checked against its filtered alignment and counted."""
    folder = raw_dir(data_root, region, chrm)
    check_coordinate_named(folder, region)
    filtered = _open_filtered(data_root, region, chrm)
    counts = bk.RegionBlocks(chrom_length)
    n_files = n_one_to_one = 0
    for member in fragment_members(folder):
        n_files += 1
        path = folder / member.unique_id
        found = bk.one_to_one(bk.read_fasta(path), bk.NONCDS_SEPARATOR)
        if found is None:
            continue
        n_one_to_one += 1
        seqs = {species: seq for species, (_, seq) in found.items()}
        if len({len(seq) for seq in seqs.values()}) != 1:
            continue  # not an alignment: the loader of stage 3 refuses it too
        blocks = bk.good_triplet_blocks([seqs[name] for name in bk.NAMES])
        if not blocks:
            continue
        filtered.take(path.name, {name: bk.kept_columns(seqs[name], blocks) for name in bk.NAMES})
        record = bk.parse_record_name(found["Human"][0])
        if record.chrm != chrm:
            msg = f"{region}: {path.name} holds a Human record of chromosome {record.chrm}, not {chrm}"
            raise bk.BlocksError(msg)
        try:
            counts.add(bk.noncds_pieces(seqs["Human"], record, blocks, strands))
        except bk.BlocksError as error:
            msg = f"{region}: {path.name}: {error}"
            raise bk.BlocksError(msg) from error
    _finish(filtered, data_root, region, chrm)
    report(f"{region}: {n_files} fragments, {n_one_to_one} one-to-one, {counts.n_fragments} with a block")
    return counts


def count_cds(chrm: str, data_root: Path, reference: Reference, report) -> bk.RegionBlocks:
    """The blocks of the codon alignment of every gene, checked against the filtered cds alignment and counted."""
    # imported here, and from the stage: it pins the numpy error state progressive_align needs
    from estimating_ud.stages import align_cds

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
            writer.writerow((region, chrm, count.n_fragments, count.n_blocks, count.length, count.n_triplets, *(int(n) for n in count.table)))


def run(chrm: str, data_root: Path, regions=tuple(bk.REGIONS), report: Callable[[str], None] | None = None) -> Path:
    """Write ``<data root>/human_triplets_sitesin_trinucmodel/chrm<chr>.csv``; return its path.

    ``report`` is called with one line per thing worth knowing (fragments used, genes left out,
    positions held twice). Raises, and writes nothing, if the blocks of a region are not its
    filtered alignment or a cds gene cannot be placed on the genome. A table of this chromosome
    written by an earlier run is removed first, so a run that stops never leaves one behind for
    ``ud mutability`` to read.
    """
    data_root = Path(data_root)
    report = report or (lambda line: None)
    path = human_triplets_sitesin_trinucmodel_csv(data_root, chrm)
    path.unlink(missing_ok=True)
    reference = load_reference(data_root, chrm)
    strands = utr_strands(reference.genes)
    counts: dict[str, bk.RegionBlocks] = {}
    for region in regions:
        try:
            if region == "cds":
                count = count_cds(chrm, data_root, reference, report)
            else:
                count = count_noncds(region, chrm, data_root, len(reference.genome), strands.get(region), report)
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
