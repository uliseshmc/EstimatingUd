"""Sperm methylation of the CpGs of GRCh38 per genomic window, two ways (docs/deSenaMethylation/methylation_data.md).

Reads ``CpGs_GRCh38_regions_methylation_<samples>.csv`` (``ud methylation-cpg-regions``): one row per
CpG of the GRCh38 genome, at the 0-based position of its C, with the methylation of one group of
samples where the data cover it. And ``methylation_CpGsites_<samples>_GRCh38_pooledreads.csv``
(``ud methylation-pooled-reads``): the methylated reads and the reads of the sites of the same
samples, added over the samples. A window is ``[start, stop)`` with ``start`` a multiple of the
window size, counted from 0 on each chromosome, and a CpG is in the window that holds its C.

Two values per window, which are not the same number:

``methylation_mean_of_cpgs``
    The plain mean of the values of the CpGs of the window that have one, the value of a CpG being
    the mean of the samples that have reads there. Every CpG counts the same, whatever its reads.
    Empty where no CpG of the window has a value.

``methylation_pooled_reads``
    ``methylated_reads / reads``: the methylated reads of every CpG of the window and of every
    sample added up, over all their reads (user's decision, 2026-12-16). A CpG and a sample count
    by their reads. Empty where the window has no read.

Neither is the value of ``ud methylation-windows``, which is on T2T-CHM13 and divides the methylated
reads of a window by its reads sample by sample, then averages the samples.

Only the windows that hold at least one CpG of the genome are written: the table read has no row
for the others, and no length of the chromosomes. So ``stop`` is always ``start`` plus the window
size, also in the last window of a chromosome, which ends before it. The table is not filtered by
reads; ``cpgs``, ``cpgs_with_value`` and ``reads`` say what a value rests on.

Nothing is written unless the table of pooled reads lists exactly the CpGs the first table marks as
in the methylation table, in its order, with the same reads.
"""

from __future__ import annotations

from pathlib import Path

import numpy
import pandas

from estimating_ud import regions

SITE_DTYPES = {"chromosome": "str", "position": "int64", "in_methylation_table": "int64", "reads": "float64", "methylation": "float64"}
POOLED_DTYPES = {"chromosome": "str", "position": "int64", "methylated_reads": "int64", "reads": "int64"}
COLUMNS = (
    "chromosome",
    "start",
    "stop",
    "cpgs",
    "cpgs_with_value",
    "methylation_mean_of_cpgs",
    "reads",
    "methylated_reads",
    "methylation_pooled_reads",
)
WINDOW = 1000


def check_window(window: int) -> int:
    if isinstance(window, bool) or not isinstance(window, int) or window < 1:
        msg = f"the window is a number of bases, 1 or more, not {window!r}"
        raise ValueError(msg)
    return window


def read_table(path: Path, dtypes: dict, chromosomes=None) -> pandas.DataFrame:
    """The columns of ``dtypes`` of a table, optionally only the rows of some chromosomes."""
    header = pandas.read_csv(path, nrows=0)
    missing = [column for column in dtypes if column not in header.columns]
    if missing:
        msg = f"{Path(path).name} has no column {', '.join(missing)}"
        raise ValueError(msg)
    table = pandas.read_csv(path, dtype=dtypes, usecols=list(dtypes))
    if chromosomes is not None:
        table = table[table["chromosome"].isin([str(c) for c in chromosomes])].reset_index(drop=True)
    if table.empty:
        msg = f"{Path(path).name} lists no CpG" + ("" if chromosomes is None else " on the chromosomes asked")
        raise ValueError(msg)
    return table


def with_pooled_reads(sites: pandas.DataFrame, pooled: pandas.DataFrame, names=("the table of CpGs", "the table of pooled reads")) -> pandas.DataFrame:
    """``sites`` with ``methylated_reads`` and ``reads`` of ``pooled``, 0 for a CpG the methylation table does not list.

    Raises unless ``pooled`` lists exactly the CpGs of ``sites`` that are in the methylation table, in
    their order, with the reads ``sites`` gives them.
    """
    listed = (sites["in_methylation_table"] == 1).to_numpy()
    of_table = sites[listed]
    same = (
        len(of_table) == len(pooled)
        and numpy.array_equal(of_table["position"].to_numpy(), pooled["position"].to_numpy())
        and numpy.array_equal(of_table["chromosome"].to_numpy(dtype=object), pooled["chromosome"].to_numpy(dtype=object))
    )
    if not same:
        msg = f"{names[1]} does not list the {len(of_table)} CpGs that {names[0]} has in the methylation table, in its order"
        raise ValueError(msg)
    if not numpy.array_equal(of_table["reads"].to_numpy(), pooled["reads"].to_numpy().astype(float)):
        msg = f"{names[1]} and {names[0]} do not give the same reads to every CpG: they are not of the same samples"
        raise ValueError(msg)
    out = sites[["chromosome", "position", "methylation"]].copy()
    for column in ("methylated_reads", "reads"):
        values = numpy.zeros(len(sites), dtype=numpy.int64)
        values[listed] = pooled[column].to_numpy()
        out[column] = values
    return out


def window_table(sites: pandas.DataFrame, window: int = WINDOW) -> pandas.DataFrame:
    """One row per chromosome and window that holds a CpG: the columns of :data:`COLUMNS`.

    ``sites`` has ``chromosome``, ``position``, ``methylation`` (empty where a CpG has no value),
    ``methylated_reads`` and ``reads`` (:func:`with_pooled_reads`). The rows are sorted by chromosome
    (1-22, X, Y) and start.
    """
    check_window(window)
    unknown = sorted(set(sites["chromosome"].unique()) - set(regions.CHROMOSOMES))
    if unknown:
        msg = f"the CpGs are on {', '.join(unknown)}, which is not among chromosomes 1-22, X and Y"
        raise ValueError(msg)
    if (sites["position"] < 0).any():
        msg = "a CpG has a position below 0"
        raise ValueError(msg)
    if (sites["methylated_reads"] > sites["reads"]).any() or (sites["methylated_reads"] < 0).any():
        msg = "a CpG has more methylated reads than reads, or fewer than 0"
        raise ValueError(msg)
    placed = pandas.DataFrame(
        {
            "chromosome": pandas.Categorical(sites["chromosome"], categories=list(regions.CHROMOSOMES)),
            "start": sites["position"] // window * window,
            "methylation": sites["methylation"],
            "reads": sites["reads"],
            "methylated_reads": sites["methylated_reads"],
        }
    )
    table = (
        placed.groupby(["chromosome", "start"], observed=True, sort=True)
        .agg(
            cpgs=("methylation", "size"),
            cpgs_with_value=("methylation", "count"),
            methylation_mean_of_cpgs=("methylation", "mean"),
            reads=("reads", "sum"),
            methylated_reads=("methylated_reads", "sum"),
        )
        .reset_index()
    )
    table.insert(2, "stop", table["start"] + window)
    table["chromosome"] = table["chromosome"].astype(str)
    table["methylation_pooled_reads"] = (table["methylated_reads"] / table["reads"]).where(table["reads"] > 0)
    return table[list(COLUMNS)]


def run(
    data_root: Path,
    samples: str = "a",
    window: int = WINDOW,
    report=print,
    out_dir: Path | None = None,
    chromosomes=None,
    pooled: Path | None = None,
) -> Path:
    """Write the window table of ``samples`` beside the table of CpGs it is made from; return its path.

    ``chromosomes``, ``out_dir`` and ``pooled`` are for trials: with ``out_dir`` the table is written
    there, under the same name; ``chromosomes`` (which needs ``out_dir``) keeps only those; ``pooled``
    is a table of pooled reads to read in place of the one of the data store.
    """
    check_window(window)
    if chromosomes is not None and out_dir is None:
        msg = "a run on some chromosomes needs out_dir: it must not replace the table of every chromosome"
        raise ValueError(msg)
    source = regions.methylation_cpg_regions(data_root, samples)
    pooled = regions.methylation_pooled_reads(data_root, samples) if pooled is None else Path(pooled)
    for needed, command in ((source, "ud methylation-cpg-regions"), (pooled, "ud methylation-pooled-reads")):
        if not needed.is_file():
            msg = f"{needed.name} is missing ({command} writes it)"
            raise FileNotFoundError(msg)
    cpgs = read_table(source, SITE_DTYPES, chromosomes)
    sites = with_pooled_reads(cpgs, read_table(pooled, POOLED_DTYPES, chromosomes), (source.name, pooled.name))
    table = window_table(sites, window)
    held = [int(table[column].sum()) for column in ("cpgs", "cpgs_with_value", "reads", "methylated_reads")]
    given = [len(sites), int(sites["methylation"].notna().sum()), int(sites["reads"].sum()), int(sites["methylated_reads"].sum())]
    if held != given:
        msg = "the windows do not hold every CpG and every read of the tables once"
        raise RuntimeError(msg)
    path = regions.methylation_grch38_windows(data_root, samples, window)
    path = path if out_dir is None else Path(out_dir) / path.name
    path.parent.mkdir(parents=True, exist_ok=True)
    partial = path.with_name(path.name + ".partial")
    try:
        table.to_csv(partial, index=False, lineterminator="\n")
        partial.replace(path)
    finally:
        partial.unlink(missing_ok=True)
    report(
        f"{len(sites)} CpGs, {given[1]} with a value, in {len(table)} windows of {window} bases; "
        f"{int(table['methylation_mean_of_cpgs'].notna().sum())} windows have a mean of CpGs, "
        f"{int(table['methylation_pooled_reads'].notna().sum())} have reads ({given[3]} methylated reads of {given[2]})"
    )
    return path
