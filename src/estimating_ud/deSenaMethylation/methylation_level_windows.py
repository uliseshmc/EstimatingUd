"""Stretches of GRCh38 of low and of high sperm methylation, from the window table (docs/deSenaMethylation/methylation_data.md).

Reads ``CpGs_GRCh38_methylation_<samples>_window<W>.csv`` (``ud methylation-grch38-windows``) and
its ``methylation_pooled_reads`` column: per window, the methylated reads of every CpG and every
sample over all their reads. Writes two tables with the columns ``chromosome``, ``start``, ``stop``:

``CpGs_lowmethylation_<samples>_windows.csv``
    the windows whose value is lower than the threshold (0.5);
``CpGs_highmethylation_<samples>_windows.csv``
    the windows whose value is higher than the threshold,

each with consecutive windows joined into one row. Two windows are consecutive when they are on the
same chromosome and the second starts where the first stops. So a row is ``[start, stop)``, 0-based
on GRCh38, and its length is a whole number of windows. Rows of one table never touch.

A window is in neither table, and ends a stretch, when its value is exactly the threshold, when it
has no value (no read), or when it is not in the window table (it holds no CpG of the genome). The
stretches are therefore not a division of the genome.

Each file begins with lines that start with ``#``: the threshold, the table and column the file
was computed from, and that its rows are joined windows. Read it with
``pandas.read_csv(path, comment="#", dtype={"chromosome": str})``.

With another window size or threshold the names end in ``_window<W>_threshold<T>``
(``regions.methylation_level_windows``), so those never replace the tables of 1 kb and 0.5.
"""

from __future__ import annotations

import datetime
from pathlib import Path

import numpy
import pandas

from estimating_ud import regions

COMMAND = "ud methylation-level-windows"
VALUE = "methylation_pooled_reads"
DTYPES = {"chromosome": "str", "start": "int64", "stop": "int64", VALUE: "float64"}
COLUMNS = ("chromosome", "start", "stop")
LEVELS = {"low": ("lower than", "<"), "high": ("higher than", ">")}
WINDOW = regions.METHYLATION_LEVEL_WINDOW
THRESHOLD = regions.METHYLATION_LEVEL_THRESHOLD


def check_threshold(threshold: float) -> float:
    if isinstance(threshold, bool) or not isinstance(threshold, (int, float)) or not 0 <= threshold <= 1:
        msg = f"the threshold is a methylation level, from 0 to 1, not {threshold!r}"
        raise ValueError(msg)
    return float(threshold)


def read_windows(path: Path, window: int) -> pandas.DataFrame:
    """The windows of the table of ``ud methylation-grch38-windows``, checked: its order and its window size."""
    name = Path(path).name
    header = pandas.read_csv(path, nrows=0)
    missing = [column for column in DTYPES if column not in header.columns]
    if missing:
        msg = f"{name} has no column {', '.join(missing)}"
        raise ValueError(msg)
    table = pandas.read_csv(path, dtype=DTYPES, usecols=list(DTYPES))
    if table.empty:
        msg = f"{name} lists no window"
        raise ValueError(msg)
    unknown = sorted(set(table["chromosome"].unique()) - set(regions.CHROMOSOMES))
    if unknown:
        msg = f"{name} has windows on {', '.join(unknown)}, which is not among chromosomes 1-22, X and Y"
        raise ValueError(msg)
    if ((table["stop"] - table["start"]) != window).any() or (table["start"] % window != 0).any() or (table["start"] < 0).any():
        msg = f"{name} is not a table of windows of {window} bases that start at a multiple of {window}"
        raise ValueError(msg)
    order = pandas.Categorical(table["chromosome"], categories=list(regions.CHROMOSOMES)).codes.astype(numpy.int64)
    start = table["start"].to_numpy()
    in_order = (numpy.diff(order) > 0) | ((numpy.diff(order) == 0) & (numpy.diff(start) > 0))
    if not in_order.all():
        msg = f"the windows of {name} are not sorted by chromosome (1-22, X, Y) and start, each listed once"
        raise ValueError(msg)
    values = table[VALUE].to_numpy()
    if ((values < 0) | (values > 1)).any():
        msg = f"{name} has a {VALUE} outside 0 to 1"
        raise ValueError(msg)
    return table


def of_level(windows: pandas.DataFrame, level: str, threshold: float = THRESHOLD) -> numpy.ndarray:
    """Which windows are of ``level``: a value lower (``low``) or higher (``high``) than the threshold. A window without a value is of neither."""
    if level not in LEVELS:
        msg = f"the level is one of {', '.join(LEVELS)}, not {level!r}"
        raise ValueError(msg)
    values = windows[VALUE].to_numpy()
    return values < threshold if level == "low" else values > threshold


def joined(windows: pandas.DataFrame, chosen: numpy.ndarray) -> pandas.DataFrame:
    """The ``chosen`` windows with consecutive ones joined: one row per stretch, ``chromosome``, ``start``, ``stop``.

    ``windows`` is in the order of :func:`read_windows`. A stretch goes on while the next row of
    ``windows`` is chosen too, is on the same chromosome and starts where this one stops.
    """
    chromosome = windows["chromosome"].to_numpy(dtype=object)
    start = windows["start"].to_numpy()
    stop = windows["stop"].to_numpy()
    follows = numpy.zeros(len(windows), dtype=bool)  # this window continues the stretch of the row before
    follows[1:] = chosen[1:] & chosen[:-1] & (chromosome[1:] == chromosome[:-1]) & (start[1:] == stop[:-1])
    first = numpy.flatnonzero(chosen & ~follows)
    last = numpy.flatnonzero(chosen & ~numpy.append(follows[1:], False))
    return pandas.DataFrame({"chromosome": chromosome[first], "start": start[first], "stop": stop[last]}, columns=list(COLUMNS))


def check_stretches(stretches: pandas.DataFrame, windows: pandas.DataFrame, chosen: numpy.ndarray, window: int) -> None:
    """Raise unless the stretches hold the chosen windows, each once, and no two of them touch."""
    length = stretches["stop"] - stretches["start"]
    if (length <= 0).any() or (length % window != 0).any() or int(length.sum()) != int(chosen.sum()) * window:
        msg = "the stretches do not hold every window of the level once"
        raise RuntimeError(msg)
    same = stretches["chromosome"].to_numpy(dtype=object)[1:] == stretches["chromosome"].to_numpy(dtype=object)[:-1]
    if (same & (stretches["start"].to_numpy()[1:] <= stretches["stop"].to_numpy()[:-1])).any():
        msg = "two stretches of one chromosome touch or are out of order"
        raise RuntimeError(msg)
    # every chosen window lies in the stretch found for it by position
    keys = pandas.MultiIndex.from_frame(windows.loc[chosen, ["chromosome", "start"]])
    starts = numpy.repeat(stretches["start"].to_numpy(), (length // window).to_numpy()) + numpy.concatenate(
        [numpy.arange(0, n, window) for n in length.to_numpy()] or [numpy.empty(0, dtype=numpy.int64)]
    )
    held = pandas.MultiIndex.from_arrays([numpy.repeat(stretches["chromosome"].to_numpy(dtype=object), (length // window).to_numpy()), starts])
    if not keys.equals(held):
        msg = "the stretches are not made of the windows of the level"
        raise RuntimeError(msg)


def metadata(level: str, threshold: float, window: int, samples: str, source: str, n_windows: int, n_stretches: int, written: str) -> list[str]:
    """The lines that begin a table, each from ``#``: what the rows are and what they were computed from."""
    words, sign = LEVELS[level]
    return [
        f"# Stretches of GRCh38 where {VALUE} is {words} {threshold:g}: consecutive windows of {window} bases, joined",
        f"# level: {level} ({VALUE} {sign} {threshold:g})",
        f"# threshold: {threshold:g}; a window whose value is exactly {threshold:g} is in neither table",
        f"# source_file: {source} (written by ud methylation-grch38-windows)",
        f"# source_column: {VALUE} (methylated reads of every CpG and sample of the window, over all their reads)",
        f"# samples: {samples} ({SAMPLES[samples]})",
        f"# window: {window} bases; a row is one or more windows of the source file joined, where each starts at the stop of the one before on the same chromosome",
        "# not in a row, and ending one: a window with the value at the threshold, with no value (no read), or absent from the source file (no CpG)",
        "# coordinates: [start, stop), 0-based, on the GRCh38 chromosome",
        f"# windows_joined: {n_windows} windows in {n_stretches} rows",
        f"# written: {written} by {COMMAND}",
        '# read with: pandas.read_csv(path, comment="#", dtype={"chromosome": str})',
    ]


SAMPLES = {
    "ab": "the 20 sperm samples of GSE222340, both time points",
    "a": "the 10 sperm samples of time point a of GSE222340",
    "b": "the 10 sperm samples of time point b of GSE222340",
}


def write(path: Path, lines: list[str], stretches: pandas.DataFrame) -> None:
    partial = path.with_name(path.name + ".partial")
    try:
        with partial.open("w") as out:
            out.write("\n".join(lines) + "\n")
            stretches.to_csv(out, index=False, lineterminator="\n")
        partial.replace(path)
    finally:
        partial.unlink(missing_ok=True)


def run(
    data_root: Path,
    samples: str = "a",
    window: int = WINDOW,
    threshold: float = THRESHOLD,
    report=print,
    out_dir: Path | None = None,
    written: str | None = None,
) -> dict[str, Path]:
    """Write the table of low and the table of high methylation of ``samples``; return their paths by level.

    ``out_dir`` is for trials: the tables are written there, under the same names. ``written`` is the
    date put in the first lines (today's by default).
    """
    threshold = check_threshold(threshold)
    source = regions.methylation_grch38_windows(data_root, samples, window)
    if not source.is_file():
        msg = f"{source.name} is missing (ud methylation-grch38-windows writes it)"
        raise FileNotFoundError(msg)
    windows = read_windows(source, window)
    written = datetime.date.today().isoformat() if written is None else written
    tables = {}
    for level in LEVELS:
        chosen = of_level(windows, level, threshold)
        stretches = joined(windows, chosen)
        check_stretches(stretches, windows, chosen, window)
        path = regions.methylation_level_windows(data_root, level, samples, window, threshold)
        path = path if out_dir is None else Path(out_dir) / path.name
        tables[level] = (path, metadata(level, threshold, window, samples, source.name, int(chosen.sum()), len(stretches), written), stretches)
    for path, lines, stretches in tables.values():
        path.parent.mkdir(parents=True, exist_ok=True)
        write(path, lines, stretches)
    values = windows[VALUE]
    report(
        f"{len(windows)} windows of {window} bases in {source.name}: "
        + ", ".join(
            f"{int(of_level(windows, level, threshold).sum())} {LEVELS[level][0]} {threshold:g} in {len(tables[level][2])} stretches" for level in LEVELS
        )
        + f"; {int((values == threshold).sum())} at {threshold:g} and {int(values.isna().sum())} without a value are in neither"
    )
    return {level: path for level, (path, _, _) in tables.items()}
