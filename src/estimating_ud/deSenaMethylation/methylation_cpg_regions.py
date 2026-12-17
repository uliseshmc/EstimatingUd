"""Every CpG of the installed GRCh38 genome with its genomic region and its sperm methylation (docs/deSenaMethylation/methylation_data.md).

One row per CpG of chromosomes 1-22, X and Y: every ``C`` followed by ``G`` on the plus strand of the
Human genome of ``<data root>/install``, read as ``ud methylation-liftover`` reads it (soft-masked
bases count as their upper case). A CpG is the same two bases on both strands, so it is listed once,
at the 0-based position of its C on the plus strand, as in ``methylation_CpGsites_{ab,a,b}_GRCh38.csv``.

``region`` is the region of the C and ``region_g`` the region of the G, among the eleven regions
:func:`estimating_ud.triplet_coords.chromosome_blocks` divides the chromosome into: the regions of
the constraint as the extraction of 2026-12-14 defines them, ``intergenic_RNA`` and ``other``. The
two differ only where a region ends between the C and the G. The region is where the annotation
puts the position; it does not say whether the position is in a filtered alignment.

The four value columns are those of the methylation table on GRCh38 of one group of samples
(``ab``, ``a`` or ``b``), copied unchanged, and empty for a CpG the table does not list
(``in_methylation_table`` 0). A CpG the table lists without reads in any sample of the group has
``samples_with_reads`` 0 and an empty ``methylation``. The table is not filtered by reads.

Nothing is written unless every site of the methylation table is a CpG of the genome: the lift-over
kept only such sites, so a site that is not one means another genome or shifted positions. The table
and its summary (the CpGs counted per chromosome and region) are written side by side in
``<data root>/methylation_coordinates/`` (user's decision, 2026-12-16: the summary is kept with the
methylation data, not in the results tables), under a ``.partial`` name, and renamed when both are
complete.
"""

from __future__ import annotations

from pathlib import Path
from typing import Callable, Sequence

import numpy
import pandas

from estimating_ud import regions, triplet_coords
from estimating_ud.deSenaMethylation import methylation_liftover

VALUE_COLUMNS = methylation_liftover.VALUE_COLUMNS  # samples_with_reads, min_reads, reads, methylation
COUNT_COLUMNS = VALUE_COLUMNS[:-1]  # whole numbers; empty where the table does not list the CpG
COLUMNS = ("chromosome", "position", "region", "region_g", "in_methylation_table", *VALUE_COLUMNS)
SUMMARY_COLUMNS = ("chromosome", "region", "cpgs", "cpgs_in_methylation_table", "cpgs_with_value", "cpgs_g_in_another_region")
ALL_CHROMOSOMES = "all"  # the rows of the summary that add the chromosomes up
TABLE_DTYPES = {
    "chromosome": "str",
    "position": "int64",
    "samples_with_reads": "int64",
    "min_reads": "int64",
    "reads": "int64",
    "methylation": "float64",
}
ROWS_AT_A_TIME = 2_000_000
C, G = methylation_liftover.C, methylation_liftover.G


def cpg_positions(sequence: numpy.ndarray) -> numpy.ndarray:
    """0-based position of every C that is followed by a G; ``sequence`` is upper-case bytes as numbers."""
    return numpy.flatnonzero((sequence[:-1] == C) & (sequence[1:] == G)).astype(numpy.int64)


def block_starts(blocks: dict[str, Sequence[triplet_coords.Block]], chrom_length: int) -> tuple[numpy.ndarray, numpy.ndarray]:
    """(start of every block, its region as an index into ``blocks``), sorted by start.

    Raises unless the blocks follow one another from 0 to ``chrom_length`` with nothing between them
    and nothing shared: every position is then in exactly one block.
    """
    placed = sorted((block.start, block.stop, code) for code, region in enumerate(blocks) for block in blocks[region])
    if not placed:
        msg = "no block of any region"
        raise ValueError(msg)
    starts = numpy.array([start for start, _, _ in placed], dtype=numpy.int64)
    stops = numpy.array([stop for _, stop, _ in placed], dtype=numpy.int64)
    codes = numpy.array([code for _, _, code in placed], dtype=numpy.int8)
    if starts[0] != 0 or stops[-1] != chrom_length or not numpy.array_equal(stops[:-1], starts[1:]) or (stops <= starts).any():
        msg = f"the blocks of the regions do not divide the {chrom_length} positions of the chromosome"
        raise ValueError(msg)
    return starts, codes


def region_codes(positions: numpy.ndarray, starts: numpy.ndarray, codes: numpy.ndarray) -> numpy.ndarray:
    """The region, as its index, of each position: that of the block the position is in."""
    return codes[numpy.searchsorted(starts, positions, side="right") - 1]


def read_methylation(path: Path, chromosomes=None) -> dict[str, pandas.DataFrame]:
    """The methylation table on GRCh38, one frame per chromosome (position and the four values), in its order.

    With ``chromosomes``, only those are kept.
    """
    header = pandas.read_csv(path, nrows=0)
    missing = [column for column in TABLE_DTYPES if column not in header.columns]
    if missing:
        msg = f"{Path(path).name} has no column {', '.join(missing)}"
        raise ValueError(msg)
    wanted = None if chromosomes is None else {str(c) for c in chromosomes}
    parts: dict[str, list[pandas.DataFrame]] = {}
    for chunk in pandas.read_csv(path, dtype=TABLE_DTYPES, usecols=list(TABLE_DTYPES), chunksize=ROWS_AT_A_TIME):
        for name, rows in chunk.groupby("chromosome", sort=False):
            if wanted is None or name in wanted:
                parts.setdefault(str(name), []).append(rows[["position", *VALUE_COLUMNS]])
    return {name: pandas.concat(frames, ignore_index=True) for name, frames in parts.items()}


def rows_in_cpgs(cpgs: numpy.ndarray, positions: numpy.ndarray, chrm: str, table_name: str) -> numpy.ndarray:
    """Where each position of the methylation table is in ``cpgs`` (sorted). Raises if one is not a CpG, or is listed twice."""
    if len(positions) > 1 and (numpy.diff(positions) <= 0).any():
        at = int(numpy.flatnonzero(numpy.diff(positions) <= 0)[0])
        msg = (
            f"{table_name}: the positions of chromosome {chrm} are not in increasing order, or one is listed twice "
            f"({positions[at]} then {positions[at + 1]})"
        )
        raise ValueError(msg)
    rows = numpy.searchsorted(cpgs, positions)
    found = rows < len(cpgs)
    found[found] = cpgs[rows[found]] == positions[found]
    if not found.all():
        msg = (
            f"{table_name}: {int((~found).sum())} of the {len(positions)} sites of chromosome {chrm} are not CG in the "
            f"genome (the first at position {int(positions[~found][0])}); nothing was written"
        )
        raise ValueError(msg)
    return rows


def chromosome_table(
    chrm: str,
    sequence: numpy.ndarray,
    blocks: dict[str, Sequence[triplet_coords.Block]],
    methylation: pandas.DataFrame | None,
    table_name: str = "the methylation table",
) -> pandas.DataFrame:
    """The rows of one chromosome: its CpGs in order, their two regions, and the values of ``methylation``.

    ``sequence`` is the chromosome as upper-case bytes, ``blocks`` its regions
    (:func:`estimating_ud.triplet_coords.chromosome_blocks`) and ``methylation`` the rows of the
    methylation table on this chromosome, or ``None`` if it lists none.
    """
    cpgs = cpg_positions(sequence)
    starts, codes = block_starts(blocks, len(sequence))
    names = list(blocks)
    listed = numpy.zeros(len(cpgs), dtype=bool)
    rows = numpy.empty(0, dtype=numpy.int64)
    if methylation is not None and len(methylation):
        rows = rows_in_cpgs(cpgs, methylation["position"].to_numpy(), chrm, table_name)
        listed[rows] = True
    table = {
        "chromosome": pandas.Categorical.from_codes(numpy.zeros(len(cpgs), dtype=numpy.int8), categories=[str(chrm)]),
        "position": cpgs,
        "region": pandas.Categorical.from_codes(region_codes(cpgs, starts, codes), categories=names),
        "region_g": pandas.Categorical.from_codes(region_codes(cpgs + 1, starts, codes), categories=names),
        "in_methylation_table": listed.astype(numpy.int8),
    }
    for column in COUNT_COLUMNS:
        values = numpy.zeros(len(cpgs), dtype=numpy.int64)
        if len(rows):
            values[rows] = methylation[column].to_numpy()
        table[column] = pandas.arrays.IntegerArray(values, ~listed)  # empty where the table does not list the CpG
    level = numpy.full(len(cpgs), numpy.nan)
    if len(rows):
        level[rows] = methylation["methylation"].to_numpy()
    table["methylation"] = level
    return pandas.DataFrame(table)[list(COLUMNS)]


def summary_rows(table: pandas.DataFrame) -> pandas.DataFrame:
    """Per region of the C, on one chromosome: its CpGs, those the methylation table lists, those with a value,
    and those whose G is in another region. Every region has a row, also one without a CpG."""
    counted = pandas.DataFrame(
        {
            "region": table["region"],
            "cpgs": 1,
            "cpgs_in_methylation_table": table["in_methylation_table"].astype("int64"),
            "cpgs_with_value": table["methylation"].notna().astype("int64"),
            "cpgs_g_in_another_region": (table["region"].astype(str) != table["region_g"].astype(str)).astype("int64"),
        }
    )
    rows = counted.groupby("region", observed=False, sort=True).sum().reset_index()  # in the order of the regions
    rows["region"] = rows["region"].astype(str)
    rows.insert(0, "chromosome", str(table["chromosome"].cat.categories[0]))
    return rows[list(SUMMARY_COLUMNS)]


def summary_table(per_chromosome: Sequence[pandas.DataFrame]) -> pandas.DataFrame:
    """The rows of every chromosome, then one row per region that adds the chromosomes up."""
    rows = pandas.concat(per_chromosome, ignore_index=True)
    total = rows.drop(columns="chromosome").groupby("region", sort=False).sum().reset_index()
    total.insert(0, "chromosome", ALL_CHROMOSOMES)
    return pandas.concat([rows, total], ignore_index=True)[list(SUMMARY_COLUMNS)]


def open_blocks(data_root: Path) -> Callable[[str, int], dict[str, list[triplet_coords.Block]]]:
    """Function giving the blocks of every region of a chromosome of the install, from its name and length."""
    data_root = Path(data_root)
    annot, _, _ = triplet_coords.open_install(data_root / "install")
    return lambda chrm, length: triplet_coords.chromosome_blocks(annot, str(chrm), length, data_root)


def run(
    data_root: Path,
    samples: str = "a",
    chromosomes=None,
    report=print,
    genome: Callable[[str], numpy.ndarray] | None = None,
    blocks_of: Callable[[str, int], dict] | None = None,
    out_dir: Path | None = None,
) -> list[Path]:
    """Write the table of every CpG with its regions and the methylation of ``samples``, and its summary.

    Returns their paths; both are in ``<data root>/methylation_coordinates/``. ``samples`` names the
    methylation table on GRCh38 (``ab``, ``a`` or ``b``).
    ``chromosomes`` and ``out_dir`` are for trials: with ``out_dir`` the two files are written there,
    under the same names, so a trial on some chromosomes cannot replace the table of all of them.
    ``genome(chromosome)`` and ``blocks_of(chromosome, length)`` replace the installed genome and its
    annotation in the tests.
    """
    data_root = Path(data_root)
    if chromosomes is not None and out_dir is None:
        msg = "a run on some chromosomes needs out_dir: it must not replace the table of every chromosome"
        raise ValueError(msg)
    source = regions.methylation_cpg_sites_grch38(data_root, samples)
    if not source.is_file():
        msg = f"no table of CpG sites on GRCh38: {source.name} (ud methylation-liftover writes it)"
        raise FileNotFoundError(msg)
    wanted = [str(c) for c in (regions.CHROMOSOMES if chromosomes is None else chromosomes)]
    unknown = [c for c in wanted if c not in regions.CHROMOSOMES]
    if unknown or not wanted:
        msg = f"chromosomes must be among {', '.join(regions.CHROMOSOMES)}, got {', '.join(unknown) or 'none'}"
        raise ValueError(msg)
    wanted = [c for c in regions.CHROMOSOMES if c in wanted]  # each once, in the order of the tables

    methylation = read_methylation(source, None if chromosomes is None else wanted)
    elsewhere = sorted(set(methylation) - set(wanted))
    if elsewhere:
        msg = f"{source.name} lists sites on {', '.join(elsewhere)}, which is not a chromosome of the table to write"
        raise ValueError(msg)
    report(f"{sum(len(rows) for rows in methylation.values())} sites in {source.name}")

    genome = genome or methylation_liftover.open_grch38(data_root)
    blocks_of = blocks_of or open_blocks(data_root)

    written = []  # (the .partial file, the name it gets once both files are complete)

    def partial_of(path: Path) -> Path:
        path = path if out_dir is None else Path(out_dir) / path.name
        path.parent.mkdir(parents=True, exist_ok=True)
        written.append((path.with_name(path.name + ".partial"), path))
        return written[-1][0]

    try:
        partial = partial_of(regions.methylation_cpg_regions(data_root, samples))
        summaries = []
        for chrm in wanted:
            sequence = genome(chrm)
            table = chromosome_table(chrm, sequence, blocks_of(chrm, len(sequence)), methylation.pop(chrm, None), source.name)
            first = not summaries
            table.to_csv(partial, index=False, lineterminator="\n", mode="w" if first else "a", header=first)
            summaries.append(summary_rows(table))
            counts = summaries[-1].drop(columns=["chromosome", "region"]).sum()
            report(
                f"chromosome {chrm}: {counts['cpgs']} CpGs, {counts['cpgs_in_methylation_table']} in the methylation table, "
                f"{counts['cpgs_with_value']} with a value, {counts['cpgs_g_in_another_region']} with the G in another region"
            )
        summary = summary_table(summaries)
        summary.to_csv(partial_of(regions.methylation_cpg_regions_summary(data_root, samples)), index=False, lineterminator="\n")
        counts = summary[summary["chromosome"] == ALL_CHROMOSOMES].drop(columns=["chromosome", "region"]).sum()
        report(
            f"all: {counts['cpgs']} CpGs, {counts['cpgs_in_methylation_table']} in the methylation table, "
            f"{counts['cpgs_with_value']} with a value, {counts['cpgs_g_in_another_region']} with the G in another region"
        )
        for partial, path in written:
            partial.replace(path)
    finally:
        for partial, _ in written:
            partial.unlink(missing_ok=True)
    return [path for _, path in written]
