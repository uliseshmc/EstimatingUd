"""Weighted average CpG methylation of sperm in genomic windows of one chromosome (docs/deSenaMethylation/methylation_data.md).

The 20 samples of GEO series GSE222340 are read from
``<data root>/methylation_coordinates/GSE222340_RAW.tar`` without
extracting it: ten donors, each at two time points, ``a`` the younger and ``b`` the older. A file has
one row per CpG, with its methylation level and its read depth ``N``. The number of methylated reads
is not in the file; it is recovered as ``n = round(level x N)`` and every row is checked to give a
whole number.

For a window holding ``M`` CpGs the weighted average methylation is

    w = sum(n_i) / sum(N_i)        i = 1..M

A CpG no read covers adds nothing to either sum, and a window with no read has no ``w``. That is
computed for each sample on its own. The value of a group of samples (all 20, or the ten of a time
point) is the plain mean of their ``w``, every sample counting the same, and only where every sample
of the group has reads. This is how the tables of the paper are made, which this reproduces:
``sample_10kb_bins.txt`` is the per-sample table and ``cpg_methylation_100kbp_bins_CHM13.bed`` the
mean of the 20 samples. (Until 2026-12-09 a ``pooled`` table added the reads of the samples before
dividing, which weights a sample by its read depth; it is no longer written.)

Windows are ``[k x window, (k + 1) x window)`` on the positions as the files give them. The assembly
of the files is not the GRCh38 of the alignments (docs/deSenaMethylation/methylation_data.md), and the length of the
chromosome is taken as the last CpG position of any sample plus one, so the last window is partial.

Three tables are written to ``<data root>/methylation_coordinates/intermediate_files/bychromosome/``:

    chrm<chr>_window<W>_persample.csv   one row per sample and window
    chrm<chr>_window<W>_mean.csv        one row per group of samples (both, a, b) and window
    chrm<chr>_window<W>_samples.csv     one row per sample: its totals on the chromosome

With ``cpg_windows_only`` the windows are only those where at least one of the 20 samples lists a
CpG, for sizes so small that most windows of the chromosome hold none. With a window of 1 they are
the individual CpG sites. The rows of the mean table are then written as
``chrm<chr>_window<W>_mean_cpgwindows.csv``, with the same values as the rows of those windows in
the mean table, and no per-sample table is written. That table has one more column, ``min_reads``:
the smallest number of reads a sample of the group has in the window, 0 if one has none, so that
sites can be chosen by their reads in every sample.

The individual CpG sites (``cpg_windows_only`` with a window of 1) are the one exception to "only
where every sample of the group has reads" (user's decision, 2026-12-15): the value of a group at a
site is the plain mean of its samples that have reads there, and it is empty only where none has.
Where ``samples_with_reads`` equals ``samples`` it is the value the rule of the windows gives.
``write_cpg_sites`` puts the sites of every chromosome in one table per group of samples.
"""

from __future__ import annotations

import re
import tarfile
from pathlib import Path

import numpy
import pandas

from estimating_ud import regions

N_DONORS = 10
TIME_POINTS = {"a": "younger", "b": "older"}
# the groups of the mean table: every sample, then each time point
GROUPS = {"both": "both", **TIME_POINTS}
SAMPLE_NAME = re.compile(r"^GSM\d+_D(\d+)([ab])\.meth\.gz$")

COLUMNS = {"chrom": "str", "pos": "int64", "strand": "str", "context": "str", "level": "float64", "depth": "int64"}
CHUNK_ROWS = 2_000_000
# level is written with six significant digits: level x depth is within 1e-6 x depth of the count,
# which stops identifying one whole number long before this depth
MAX_DEPTH = 250_000

DEFAULT_WINDOW = 10_000


def samples_of(names, n_donors: int = N_DONORS) -> pandas.DataFrame:
    """The samples of the archive from its member names: file, sample, donor, time_point, age.

    Every member must be a sample, and every one of ``n_donors`` donors must have one ``a`` and one
    ``b``. Ordered by time point, then donor.
    """
    rows = []
    for name in names:
        match = SAMPLE_NAME.match(Path(name).name)
        if match is None:
            msg = f"{name!r} is not named GSM<number>_D<donor><a|b>.meth.gz"
            raise ValueError(msg)
        donor, time_point = int(match.group(1)), match.group(2)
        rows.append((name, f"D{donor}{time_point}", donor, time_point, TIME_POINTS[time_point]))
    table = pandas.DataFrame(rows, columns=["file", "sample", "donor", "time_point", "age"])
    if table["sample"].duplicated().any():
        msg = f"samples listed twice: {sorted(table.loc[table['sample'].duplicated(), 'sample'])}"
        raise ValueError(msg)
    donors = sorted(table["donor"].unique())
    if len(donors) != n_donors:
        msg = f"expected {n_donors} donors, found {len(donors)}: {donors}"
        raise ValueError(msg)
    for time_point in TIME_POINTS:
        have = set(table.loc[table["time_point"] == time_point, "donor"])
        if have != set(donors):
            msg = f"donors without a time point {time_point!r} sample: {sorted(set(donors) - have)}"
            raise ValueError(msg)
    return table.sort_values(["time_point", "donor"], ignore_index=True)


def methylated_reads(level: numpy.ndarray, depth: numpy.ndarray) -> numpy.ndarray:
    """``round(level x depth)``, refusing any row where that is not the count of methylated reads."""
    level = numpy.asarray(level, dtype=float)
    depth = numpy.asarray(depth, dtype=numpy.int64)
    product = level * depth
    count = numpy.rint(product)
    bad = (
        (depth < 0)
        | (depth > MAX_DEPTH)
        | ~numpy.isfinite(product)
        | (numpy.abs(product - count) > 1e-6 * depth + 1e-9)
        | (count < 0)
        | (count > depth)
    )
    if bad.any():
        i = int(numpy.flatnonzero(bad)[0])
        msg = (
            f"{int(bad.sum())} rows where level x depth is not a count of methylated reads between 0 and the "
            f"depth; the first has level {level[i]!r} and depth {int(depth[i])}"
        )
        raise ValueError(msg)
    return count.astype(numpy.int64)


def read_chromosome(handle, chrom: str, chunk_rows: int = CHUNK_ROWS):
    """(positions, methylated reads, depths) of the rows of ``chrom`` in one gzip sample file.

    The whole file is read, in the order it is written: rows of the chromosome need not be together
    or sorted. Only the exact chromosome name counts. A row of the chromosome that is not a
    plus-strand ``CpG`` row, or a position listed twice, stops the read.
    """
    positions, counts, depths = [], [], []
    reader = pandas.read_csv(
        handle, sep="\t", header=None, names=list(COLUMNS), dtype=COLUMNS, compression="gzip", chunksize=chunk_rows
    )
    for chunk in reader:
        rows = chunk[chunk["chrom"] == chrom]
        if rows.empty:
            continue
        for column, value in (("strand", "+"), ("context", "CpG")):
            other = sorted(set(rows[column]) - {value})
            if other:
                msg = f"{chrom} rows with {column} {other}: expected only {value!r}"
                raise ValueError(msg)
        depth = rows["depth"].to_numpy()
        positions.append(rows["pos"].to_numpy())
        counts.append(methylated_reads(rows["level"].to_numpy(), depth))
        depths.append(depth)
    if not positions:
        msg = f"no row of {chrom}"
        raise ValueError(msg)
    pos = numpy.concatenate(positions)
    if (pos < 0).any():
        msg = f"negative positions on {chrom}"
        raise ValueError(msg)
    if numpy.unique(pos).size != pos.size:
        msg = f"positions listed more than once on {chrom}"
        raise ValueError(msg)
    return pos, numpy.concatenate(counts), numpy.concatenate(depths)


def window_index(pos, window: int, listed=None) -> numpy.ndarray:
    """The window of each position: its number on the chromosome, or its place in ``listed``.

    ``listed`` is the sorted numbers of the windows kept; every position must be in one of them.
    """
    index = numpy.asarray(pos) // window
    return index if listed is None else numpy.searchsorted(listed, index)


def window_sums(pos, methylated, depth, window: int, n_windows: int, listed=None) -> dict[str, numpy.ndarray]:
    """Per window: CpGs listed, CpGs with at least one read, methylated reads and reads."""
    index = window_index(pos, window, listed)
    covered = numpy.asarray(depth) > 0

    def total(weights=None):
        # the weighted sums are float64: exact for whole numbers far beyond any read count here
        return numpy.rint(numpy.bincount(index, weights=weights, minlength=n_windows)).astype(numpy.int64)

    return {
        "cpgs_listed": total(),
        "cpgs_covered": total(covered),
        "methylated_reads": total(methylated),
        "reads": total(depth),
    }


def weighted_average(methylated_reads_sum, reads_sum) -> numpy.ndarray:
    """``sum(n) / sum(N)``; not a number where there is no read."""
    n = numpy.asarray(methylated_reads_sum, dtype=float)
    total = numpy.asarray(reads_sum, dtype=float)
    return numpy.divide(n, total, out=numpy.full(total.shape, numpy.nan), where=total > 0)


def window_frame(chrm: str, window: int, length: int, listed=None) -> pandas.DataFrame:
    """The windows of a chromosome of ``length`` positions; the last one ends at ``length``.

    Every window, or only those whose numbers are in ``listed``.
    """
    if listed is None:
        start = numpy.arange(0, length, window, dtype=numpy.int64)
    else:
        start = numpy.asarray(listed, dtype=numpy.int64) * window
    end = numpy.minimum(start + window, length)
    return pandas.DataFrame(
        {"chromosome": chrm, "window_start": start, "window_end": end, "partial_window": (end - start) < window}
    )


def union_counts(position_sets, window: int, n_windows: int, listed=None) -> numpy.ndarray:
    """Per window, the number of different positions in any of ``position_sets``."""
    union = numpy.unique(numpy.concatenate(list(position_sets)))
    return numpy.bincount(window_index(union, window, listed), minlength=n_windows).astype(numpy.int64)


def build_tables(
    chrm: str, window: int, samples: pandas.DataFrame, data: dict, cpg_windows_only: bool = False
) -> dict[str, pandas.DataFrame]:
    """The tables from ``data``: sample name -> (positions, methylated reads, depths).

    ``persample``, ``mean`` and ``samples``; with ``cpg_windows_only``, ``mean_cpgwindows`` and
    ``samples``. The same calculation makes both, on every window or on those that list a CpG,
    but for the value of a group at the individual CpG sites (``cpg_windows_only``, window of 1):
    the mean of its samples that have reads, where the windows ask for reads in every sample.
    """
    cpg_sites = cpg_windows_only and window == 1
    length = max(int(pos.max()) for pos, _, _ in data.values()) + 1
    listed = None
    if cpg_windows_only:
        # the windows where at least one sample lists a CpG, with reads or without
        listed = numpy.unique(numpy.concatenate([pos // window for pos, _, _ in data.values()]))
    windows = window_frame(chrm, window, length, listed)
    n_windows = len(windows)

    persample, summary = [], []
    for row in samples.itertuples():
        pos, methylated, depth = data[row.sample]
        sums = window_sums(pos, methylated, depth, window, n_windows, listed)
        frame = windows.assign(sample=row.sample, donor=row.donor, time_point=row.time_point, age=row.age, **sums)
        frame["methylation"] = weighted_average(frame["methylated_reads"], frame["reads"])
        persample.append(frame)
        n, total = int(methylated.sum()), int(depth.sum())
        summary.append(
            {
                "sample": row.sample,
                "donor": row.donor,
                "time_point": row.time_point,
                "age": row.age,
                "file": row.file,
                "chromosome": chrm,
                "cpgs_listed": int(pos.size),
                "cpgs_covered": int((depth > 0).sum()),
                "methylated_reads": n,
                "reads": total,
                "methylation": n / total if total else float("nan"),
            }
        )
    persample = pandas.concat(persample, ignore_index=True)
    summary = pandas.DataFrame(summary)
    summary["share_of_time_point_reads"] = summary["reads"] / summary.groupby("time_point")["reads"].transform("sum")

    means = []
    for group, age in GROUPS.items():
        members = samples if group == "both" else samples[samples["time_point"] == group]
        names = list(members["sample"])
        of_group = persample[persample["sample"].isin(names)]
        by_window = of_group.groupby("window_start", sort=True)
        with_reads = by_window["methylation"].count().reindex(windows["window_start"]).to_numpy()
        mean = by_window["methylation"].mean().reindex(windows["window_start"]).to_numpy()
        frame = windows.assign(
            time_point=group,
            age=age,
            samples=len(names),
            samples_with_reads=with_reads,
            # the samples do not list the same CpGs: a position counts once however many samples hold it
            cpgs_listed=union_counts((data[name][0] for name in names), window, n_windows, listed),
            cpgs_covered=union_counts(
                (data[name][0][data[name][2] > 0] for name in names), window, n_windows, listed
            ),
            reads=by_window["reads"].sum().reindex(windows["window_start"]).to_numpy(),
            # windows, as in the paper's tables: no value unless every sample of the group has reads in
            # the window. CpG sites: ``mean`` as it is, the mean of the samples that have reads
            methylation=mean if cpg_sites else numpy.where(with_reads == len(names), mean, numpy.nan),
        )
        if cpg_windows_only:
            # every sample of the group has a row for every window, so this is 0 where one has no read
            fewest = by_window["reads"].min().reindex(windows["window_start"]).to_numpy()
            frame.insert(frame.columns.get_loc("methylation"), "min_reads", fewest)
        means.append(frame)
    mean = pandas.concat(means, ignore_index=True)
    if cpg_windows_only:
        return {"mean_cpgwindows": mean, "samples": summary}
    return {"persample": persample, "mean": mean, "samples": summary}


SAMPLE_COLUMN = re.compile(r"^D(\d+)([ab])$")


def read_paper_sample_bins(path: Path, chromosomes=None) -> tuple[pandas.DataFrame, pandas.DataFrame]:
    """(bins, values) of ``sample_10kb_bins.txt`` of the paper's repository.

    The file has a header of sample names (``D1a`` ... ``D10b``), then one row per bin named
    ``<chrom>:<start>:<end>:<id>`` with one weighted average methylation per sample, and no read
    counts. ``bins`` has chromosome (without ``chr``), window_start and window_end; ``values`` one
    column per sample, on the same rows. ``chromosomes`` (names without ``chr``) keeps only those.
    """
    table = pandas.read_csv(path, sep="\t", index_col=0)
    for column in table.columns:
        if SAMPLE_COLUMN.match(column) is None:
            msg = f"column {column!r} is not named D<donor><a|b>"
            raise ValueError(msg)
    key = table.index.to_series().str.split(":", expand=True)
    if key.shape[1] != 4:
        msg = "bins are not named <chrom>:<start>:<end>:<id>"
        raise ValueError(msg)
    bins = pandas.DataFrame(
        {
            "chromosome": key[0].str.removeprefix("chr").to_numpy(),
            "window_start": key[1].astype("int64").to_numpy(),
            "window_end": key[2].astype("int64").to_numpy(),
        }
    )
    values = table.reset_index(drop=True)
    if chromosomes is not None:
        wanted = [str(c) for c in chromosomes]
        keep = bins["chromosome"].isin(wanted).to_numpy()
        absent = sorted(set(wanted) - set(bins["chromosome"]))
        if absent:
            msg = f"no bin of {', '.join('chr' + c for c in absent)}"
            raise ValueError(msg)
        bins, values = bins[keep].reset_index(drop=True), values[keep].reset_index(drop=True)
    return bins, values


def paper_sample_means(path: Path, chromosomes=None) -> pandas.DataFrame:
    """The paper's per-sample bins as the plain mean of all the samples of the file.

    One row per bin: chromosome, window_start, window_end, samples (those with a value) and
    methylation. This is the value the paper's 100 kb track holds for its own bins.
    """
    bins, values = read_paper_sample_bins(path, chromosomes)
    return bins.assign(samples=values.notna().sum(axis=1).to_numpy(), methylation=values.mean(axis=1).to_numpy())


def paper_time_point_means(path: Path, chrm: str) -> pandas.DataFrame:
    """The paper's per-sample bins of one chromosome as the plain mean of each time point.

    The file has no read counts, so every sample of a time point counts the same here, unlike the
    pooled table this module wrote until 2026-12-09. One row per time point and bin of the file: chromosome,
    window_start, window_end, time_point, age, samples (those with a value) and methylation.
    """
    bins, values = read_paper_sample_bins(path, [chrm])
    frames = []
    for time_point, age in TIME_POINTS.items():
        columns = [column for column in values.columns if SAMPLE_COLUMN.match(column).group(2) == time_point]
        if not columns:
            msg = f"no sample of time point {time_point!r}"
            raise ValueError(msg)
        of_time = values[columns]
        frames.append(
            bins.assign(
                time_point=time_point,
                age=age,
                samples=of_time.notna().sum(axis=1).to_numpy(),
                methylation=of_time.mean(axis=1).to_numpy(),
            )
        )
    return pandas.concat(frames, ignore_index=True)


def run(
    chrm: str,
    data_root: Path,
    window=DEFAULT_WINDOW,
    report=print,
    n_donors: int = N_DONORS,
    cpg_windows_only: bool = False,
) -> list[Path]:
    """Write the three tables of one chromosome for each window size; return their paths.

    ``window`` is one size or several: the archive is read once whatever their number. Nothing is
    written unless every sample was read to its end and passed the checks. With
    ``cpg_windows_only`` the tables are ``mean_cpgwindows`` and ``samples``: only the windows where
    a sample lists a CpG, and no per-sample table.
    """
    windows = [window] if isinstance(window, int) else list(dict.fromkeys(window))
    if not windows or any(not isinstance(size, int) or size < 1 for size in windows):
        msg = f"window sizes must be whole numbers of at least 1, got {window!r}"
        raise ValueError(msg)
    data_root = Path(data_root)
    archive_path = regions.methylation_archive(data_root)
    chrom = f"chr{chrm}"
    data = {}
    with tarfile.open(archive_path) as archive:
        samples = samples_of(archive.getnames(), n_donors)
        for row in samples.itertuples():
            try:
                data[row.sample] = read_chromosome(archive.extractfile(row.file), chrom)
            except ValueError as error:
                msg = f"{row.file}: {error}"
                raise ValueError(msg) from error
            pos, _, depth = data[row.sample]
            report(f"{row.sample}: {pos.size} CpGs on {chrom}, {int((depth > 0).sum())} with reads")

    listed = {name: values[0].size for name, values in data.items()}
    if len(set(listed.values())) == 1:
        report(f"every sample lists the same number of CpGs on {chrom}")
    else:
        report(f"the samples list between {min(listed.values())} and {max(listed.values())} CpGs on {chrom}")

    paths = []
    regions.methylation_bychromosome_dir(data_root).mkdir(parents=True, exist_ok=True)
    for size in windows:
        tables = build_tables(chrm, size, samples, data, cpg_windows_only)
        for name, table in tables.items():
            path = regions.methylation_table(data_root, chrm, size, name)
            table.to_csv(path, index=False, lineterminator="\n")
            paths.append(path)
    return paths


CPG_SITE_COLUMNS = ("chromosome", "position", "samples_with_reads", "min_reads", "reads", "methylation")


def write_cpg_sites(data_root: Path, chromosomes=tuple(regions.CHROMOSOMES), report=print) -> list[Path]:
    """Write every CpG site of ``chromosomes`` to one table per group of samples; return their paths.

    Three tables (``regions.METHYLATION_SITE_SAMPLES``): ``ab`` for all 20 samples, ``a`` for the
    ten of the younger time point and ``b`` for the ten of the older. Their rows are the ``both``,
    ``a`` and ``b`` rows of ``chrm<chr>_window1_mean_cpgwindows.csv``, the table ``ud
    methylation-windows --window 1 --cpg-windows-only`` writes for each chromosome, in the order of
    ``chromosomes`` and, within one, of that table. The three list the same sites, those any of the
    20 samples lists, in the same order. ``position`` is ``window_start``: the position of the CpG
    as the sample files give it, on T2T-CHM13. ``methylation`` is the mean of the samples of the
    group that have reads at the site, empty where none has; ``samples_with_reads`` is how many
    have, ``min_reads`` the fewest reads one of the group has there and ``reads`` their sum.

    The values are copied as text, so they are those of the per-chromosome tables to the last
    digit. Nothing is written if the table of a chromosome is missing, or was written with the
    earlier rule (no value unless every sample has reads), and earlier tables are replaced only
    once the three new ones are complete.
    """
    data_root = Path(data_root)
    sources = {chrm: regions.methylation_table(data_root, chrm, 1, "mean_cpgwindows") for chrm in chromosomes}
    absent = [chrm for chrm, path in sources.items() if not path.is_file()]
    if absent:
        msg = f"no window-1 mean_cpgwindows table for chromosomes {', '.join(absent)}"
        raise FileNotFoundError(msg)
    groups = {rows: regions.methylation_cpg_sites(data_root, samples) for samples, rows in regions.METHYLATION_SITE_SAMPLES.items()}
    partial = {rows: path.with_name(path.name + ".partial") for rows, path in groups.items()}
    wanted = ["chromosome", "window_start", "window_end", "time_point", "samples_with_reads", "min_reads", "reads", "methylation"]
    try:
        handles = {rows: path.open("w", newline="") for rows, path in partial.items()}
        try:
            for out in handles.values():
                out.write(",".join(CPG_SITE_COLUMNS) + "\n")
            for chrm, source in sources.items():
                written = dict.fromkeys(groups, 0)
                # everything as text: nothing is parsed and written again
                reader = pandas.read_csv(source, usecols=wanted, dtype=str, keep_default_na=False, chunksize=CHUNK_ROWS)
                for chunk in reader:
                    if (chunk["chromosome"] != chrm).any():
                        msg = f"{source.name} holds rows of another chromosome"
                        raise ValueError(msg)
                    if (chunk["window_end"].astype("int64") - chunk["window_start"].astype("int64") != 1).any():
                        msg = f"{source.name} holds windows that are not single positions"
                        raise ValueError(msg)
                    if ((chunk["methylation"] == "") & (chunk["samples_with_reads"] != "0")).any():
                        msg = (
                            f"{source.name} has sites with reads and no value: it was written with the earlier rule, "
                            f"run ud methylation-windows --chrm {chrm} --window 1 --cpg-windows-only again"
                        )
                        raise ValueError(msg)
                    other = sorted(set(chunk["time_point"]) - set(groups))
                    if other:
                        msg = f"{source.name} holds rows of the groups {other}"
                        raise ValueError(msg)
                    chunk = chunk.rename(columns={"window_start": "position"})
                    for rows, out in handles.items():
                        of_group = chunk.loc[chunk["time_point"] == rows, list(CPG_SITE_COLUMNS)]
                        of_group.to_csv(out, index=False, header=False, lineterminator="\n")
                        written[rows] += len(of_group)
                if len(set(written.values())) != 1:
                    msg = f"{source.name} does not hold the same sites for every group of samples: {written}"
                    raise ValueError(msg)
                report(f"chromosome {chrm}: {written['both']} CpG sites")
        finally:
            for out in handles.values():
                out.close()
        for rows, path in groups.items():
            partial[rows].replace(path)
    finally:
        for path in partial.values():
            path.unlink(missing_ok=True)
    return list(groups.values())
