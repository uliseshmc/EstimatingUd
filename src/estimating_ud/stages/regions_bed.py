"""Write where every genomic region lies on the Human genome, one BED file per region (``ud regions-bed``).

The regions are the eleven of :func:`estimating_ud.triplet_coords.chromosome_blocks`: cds, utr5,
utr3, introns, intronsAR, proximal5IG, proximal3IG, distalIG, intergenic_RNA, intergenicAR and
``other``. They are the positions ``eti alignments`` left unmasked when each region was extracted,
worked out from the Human annotation of the install; they are not the positions that are in a
filtered alignment. Together they divide the genome, so the eleven files share no base.

A file holds three tab-separated columns and no header (BED3)::

    22	15528191	15528334

the chromosome named as in the install (``22``, not ``chr22``), and ``[start, stop)``, 0-based, on
the plus strand. The rows are those of every chromosome one after the other, the chromosomes in the
order of their names as text (1, 10, 11, ..., 19, 2, 20, ..., X, Y) and the rows of a chromosome by
start, which is the order ``sort -k1,1 -k2,2n`` gives and ``bedtools`` asks of sorted input.

What is written (user's decisions, 2026-12-17):

- A stretch of ``N`` is in no region: every block is cut with
  :func:`estimating_ud.triplet_counts.split_at_unknown`, as it is before its trinucleotides are
  counted. So the bases of a file are the bases ``ud human-triplets`` counted for the region, and
  the eleven files hold every A, C, G and T of the chromosomes once.
- There is no strand column. cds, utr5 and utr3 blocks are cut where the strand of their genes
  changes, so two of them can touch; rows that touch are written as one row. A file therefore has
  no two rows that overlap or touch, and can have fewer rows than the region has blocks.

Nothing is written unless, on every chromosome, the pieces of each region are the ``n_blocks`` and
``length`` of its count table (``human_triplets/chrm<chr>.csv``, where there is one: there is none
for Y), the regions share no position, and their bases add up to the A, C, G and T of the chromosome.
"""

from __future__ import annotations

import csv
from pathlib import Path
from typing import Callable, Sequence

import numpy

from estimating_ud import regions, triplet_coords, triplet_counts
from estimating_ud.genic_coords import Interval, merge, overlaps_between, total
from estimating_ud.triplet_coords import Block

Counted = dict[str, tuple[int, int]]  # region -> (pieces, bases)


def region_pieces(codes: numpy.ndarray, blocks: dict[str, Sequence[Block]]) -> dict[str, list[Block]]:
    """The blocks of every region cut at the positions that are not A, C, G or T."""
    return {
        region: [piece for block in region_blocks for piece in triplet_counts.split_at_unknown(codes, block)]
        for region, region_blocks in blocks.items()
    }


def sizes(pieces: dict[str, Sequence[Block]]) -> Counted:
    """(number of pieces, number of bases) of every region."""
    return {region: (len(region_pieces), sum(piece.length for piece in region_pieces)) for region, region_pieces in pieces.items()}


def bed_intervals(pieces: Sequence[Block]) -> list[Interval]:
    """The rows of one region on one chromosome: the pieces without their strand, those that touch joined.

    Raises if two pieces share a position: joining them would hide that a base was given twice.
    """
    intervals = merge((piece.start, piece.stop) for piece in pieces)
    bases = sum(piece.length for piece in pieces)
    if total(intervals) != bases:
        msg = f"the pieces hold {bases} bases and cover {total(intervals)} positions: some overlap"
        raise RuntimeError(msg)
    return intervals


def read_counted(path: Path) -> Counted:
    """``n_blocks`` and ``length`` of every region in a count table of ``ud human-triplets``."""
    with Path(path).open(newline="") as handle:
        return {row["Region"]: (int(row["n_blocks"]), int(row["length"])) for row in csv.DictReader(handle)}


def check_counted(chrm: str, found: Counted, counted: Counted, name: str) -> None:
    """Raise unless the pieces of every region are the pieces and bases of the count table ``name``."""
    if found == counted:
        return
    differ = [
        f"{region} {found.get(region, 'absent')} here and {counted.get(region, 'absent')} in the table"
        for region in dict.fromkeys([*found, *counted])
        if found.get(region) != counted.get(region)
    ]
    msg = (
        f"chromosome {chrm}: the regions are not those {name} was counted on, as (pieces, bases): "
        f"{'; '.join(differ)}. Run ud human-triplets --chrm {chrm} again if the annotation or a list file changed."
    )
    raise RuntimeError(msg)


def chromosome_rows(
    chrm: str,
    codes: numpy.ndarray,
    blocks: dict[str, Sequence[Block]],
    counts_csv: Path | None,
) -> tuple[dict[str, list[Interval]], Counted]:
    """(rows of every region, pieces and bases of every region) of one chromosome, after every check.

    ``codes`` is the chromosome from :func:`estimating_ud.triplet_counts.encode` and ``blocks`` its
    regions. ``counts_csv`` is the count table to compare with, or ``None`` where there is none.
    """
    if tuple(blocks) != triplet_coords.REGIONS:
        msg = f"chromosome {chrm}: the regions are {', '.join(blocks)}, not the eleven of triplet_coords"
        raise RuntimeError(msg)
    pieces = region_pieces(codes, blocks)
    found = sizes(pieces)
    if counts_csv is not None:
        check_counted(chrm, found, read_counted(counts_csv), Path(counts_csv).name)
    try:
        rows = {region: bed_intervals(region_pieces) for region, region_pieces in pieces.items()}
    except RuntimeError as error:
        msg = f"chromosome {chrm}: {error}"
        raise RuntimeError(msg) from error
    shared = overlaps_between(rows)
    if shared:
        msg = f"chromosome {chrm}: regions share positions: {shared}"
        raise RuntimeError(msg)
    bases = sum(n_bases for _, n_bases in found.values())
    known = int((codes != triplet_counts.UNKNOWN).sum())
    if bases != known:
        msg = f"chromosome {chrm}: the regions hold {bases} bases, the chromosome {known} A, C, G and T"
        raise RuntimeError(msg)
    return rows, found


def open_genome(data_root: Path) -> tuple[Callable[[str], numpy.ndarray], Callable[[str, int], dict[str, list[Block]]]]:
    """(function giving a chromosome of the install as codes, function giving its regions from name and length)."""
    data_root = Path(data_root)
    annot, genome_name, config = triplet_coords.open_install(data_root / "install")
    codes_of = triplet_counts.open_sequences(config, genome_name)
    return codes_of, lambda chrm, length: triplet_coords.chromosome_blocks(annot, str(chrm), length, data_root)


def run(
    data_root: Path,
    chromosomes=None,
    out_dir: Path | None = None,
    report=print,
    genome: Callable[[str], numpy.ndarray] | None = None,
    blocks_of: Callable[[str, int], dict] | None = None,
) -> list[Path]:
    """Write ``<region>.bed`` for the eleven regions; return the paths, in the order of ``triplet_coords.REGIONS``.

    The files go to ``<data root>/annotations_coordinates/genomic_regions/`` and replace what is there.
    ``chromosomes`` and ``out_dir`` are for trials: with ``out_dir`` the files are written there, under
    the same names, so a trial on some chromosomes cannot replace the files of all of them.
    ``genome(chromosome)`` and ``blocks_of(chromosome, length)`` replace the installed genome and its
    annotation in the tests.
    """
    data_root = Path(data_root)
    if chromosomes is not None and out_dir is None:
        msg = "a run on some chromosomes needs out_dir: it must not replace the files of every chromosome"
        raise ValueError(msg)
    wanted = [str(c) for c in (regions.CHROMOSOMES if chromosomes is None else chromosomes)]
    unknown = [c for c in wanted if c not in regions.CHROMOSOMES]
    if unknown or not wanted:
        msg = f"chromosomes must be among {', '.join(regions.CHROMOSOMES)}, got {', '.join(unknown) or 'none'}"
        raise ValueError(msg)
    wanted = sorted(set(wanted))  # each once, in the order of their names as text: the order of the rows

    if genome is None or blocks_of is None:
        installed_genome, installed_blocks = open_genome(data_root)
        genome, blocks_of = genome or installed_genome, blocks_of or installed_blocks

    paths = {region: regions.genomic_region_bed(data_root, region) for region in triplet_coords.REGIONS}
    if out_dir is not None:
        paths = {region: Path(out_dir) / path.name for region, path in paths.items()}
    partials = {region: path.with_name(path.name + ".partial") for region, path in paths.items()}
    totals = {region: [0, 0] for region in paths}  # rows, bases
    try:
        for partial in partials.values():
            partial.parent.mkdir(parents=True, exist_ok=True)
            partial.write_text("")
        for chrm in wanted:
            codes = genome(chrm)
            counts_csv = regions.human_triplets_csv(data_root, chrm)
            compared = counts_csv.is_file()
            rows, found = chromosome_rows(chrm, codes, blocks_of(chrm, len(codes)), counts_csv if compared else None)
            for region, intervals in rows.items():
                with partials[region].open("a", newline="") as out:
                    out.writelines(f"{chrm}\t{start}\t{stop}\n" for start, stop in intervals)
                totals[region][0] += len(intervals)
                totals[region][1] += found[region][1]
            report(
                f"chromosome {chrm}: {sum(len(intervals) for intervals in rows.values())} rows, "
                f"{sum(n_bases for _, n_bases in found.values())} bases; "
                + (f"the pieces and bases of {counts_csv.name}" if compared else "no count table to compare with")
            )
        for region, partial in partials.items():
            partial.replace(paths[region])
    finally:
        for partial in partials.values():
            partial.unlink(missing_ok=True)
    for region, (n_rows, n_bases) in totals.items():
        report(f"{paths[region].name}: {n_rows} rows, {n_bases} bases")
    report(f"all: {sum(n for n, _ in totals.values())} rows, {sum(n for _, n in totals.values())} bases")
    return list(paths.values())
