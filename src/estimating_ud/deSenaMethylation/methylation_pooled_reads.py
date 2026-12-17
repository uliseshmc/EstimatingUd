"""Methylated reads and reads of every CpG site on GRCh38, added over the samples of a group (docs/deSenaMethylation/methylation_data.md).

The site tables hold, for a group of samples, the mean of the samples' methylation levels and
their reads added up; the methylated reads are in no table. Here they are recovered from the sample
files of ``<data root>/methylation_coordinates/GSE222340_RAW.tar``, as ``ud methylation-windows``
recovers them (``round(level x depth)``, every row checked), and added over the samples of the
group at each site. That is what a pooled average needs: methylated reads over reads, all samples
together, which weights a sample by its reads (user's decision, 2026-12-16, for the windows on
GRCh38 of ``ud methylation-grch38-windows``; the windows of ``ud methylation-windows`` keep the rule
of 2026-12-09, every sample counting the same).

The sample files are on T2T-CHM13. A site is placed on GRCh38 by its row in
``methylation_CpGsites_<samples>_GRCh38.csv`` (``ud methylation-liftover``), which gives the
T2T-CHM13 position of every site it kept; a site of a sample file that table does not hold is left
out. Nothing is lifted again.

Nothing is written unless the reads added here equal the ``reads`` column of that table at every
site: that is the same sum, made by ``ud methylation-windows`` from the same files, so a difference
means a wrong join or other samples. Written: ``methylation_CpGsites_<samples>_GRCh38_pooledreads.csv``
beside the table of the sites, with its rows in its order: ``chromosome``, ``position`` (GRCh38,
0-based, the C), ``methylated_reads`` and ``reads``.
"""

from __future__ import annotations

import tarfile
from pathlib import Path

import numpy
import pandas

from estimating_ud import regions
from estimating_ud.deSenaMethylation import methylation_windows

COLUMNS = ("chromosome", "position", "methylated_reads", "reads")
SITE_DTYPES = {"chromosome": "str", "position": "int64", "chm13_chromosome": "str", "chm13_position": "int64", "reads": "int64"}
ROWS_AT_A_TIME = 2_000_000
POSITION_BITS = 40  # a chromosome and a position in one number: the chromosome above these bits
NO_CHROMOSOME = -1


def chromosome_codes(names) -> numpy.ndarray:
    """Index in ``regions.CHROMOSOMES`` of each name, ``NO_CHROMOSOME`` for any other sequence."""
    index = {name: i for i, name in enumerate(regions.CHROMOSOMES)}
    names = pandas.Series(names, dtype="str")
    return names.map(index).fillna(NO_CHROMOSOME).to_numpy(dtype=numpy.int64)


def site_keys(codes: numpy.ndarray, positions: numpy.ndarray) -> numpy.ndarray:
    return (codes.astype(numpy.int64) << POSITION_BITS) | positions.astype(numpy.int64)


def read_sites(path: Path, chromosomes=None) -> pandas.DataFrame:
    """The sites of the table on GRCh38: where each is on GRCh38 and on T2T-CHM13, and its reads.

    With ``chromosomes`` (GRCh38 names), only the sites on those.
    """
    header = pandas.read_csv(path, nrows=0)
    missing = [column for column in SITE_DTYPES if column not in header.columns]
    if missing:
        msg = f"{Path(path).name} has no column {', '.join(missing)}"
        raise ValueError(msg)
    wanted = None if chromosomes is None else {str(c) for c in chromosomes}
    chunks = pandas.read_csv(path, dtype=SITE_DTYPES, usecols=list(SITE_DTYPES), chunksize=ROWS_AT_A_TIME)
    sites = pandas.concat([chunk if wanted is None else chunk[chunk["chromosome"].isin(wanted)] for chunk in chunks], ignore_index=True)
    if sites.empty:
        msg = f"no CpG site in {Path(path).name} for the chromosomes asked"
        raise ValueError(msg)
    return sites


def samples_of_group(table: pandas.DataFrame, samples: str) -> pandas.DataFrame:
    """The rows of ``methylation_windows.samples_of`` that belong to ``ab`` (all), ``a`` or ``b``."""
    group = regions.METHYLATION_SITE_SAMPLES.get(samples)
    if group is None:
        msg = f"samples must be one of {', '.join(regions.METHYLATION_SITE_SAMPLES)}, got {samples!r}"
        raise ValueError(msg)
    return table if group == "both" else table[table["time_point"] == group].reset_index(drop=True)


class Sums:
    """Methylated reads and reads of every site of a table, added over the sample files given to it.

    ``chm13_chromosome`` and ``chm13_position`` say where each site is in the sample files.
    """

    def __init__(self, chm13_chromosome, chm13_position) -> None:
        codes = chromosome_codes(chm13_chromosome)
        positions = numpy.asarray(chm13_position, dtype=numpy.int64)
        if (codes == NO_CHROMOSOME).any() or (positions < 0).any() or (positions >= 1 << POSITION_BITS).any():
            msg = "a site is on no chromosome of T2T-CHM13 among 1-22, X and Y, or its position cannot be read"
            raise ValueError(msg)
        keys = site_keys(codes, positions)
        self.order = numpy.argsort(keys, kind="stable")
        self.keys = keys[self.order]
        if len(keys) > 1 and (numpy.diff(self.keys) == 0).any():
            msg = "two sites of the table are at one position of T2T-CHM13"
            raise ValueError(msg)
        self.codes = numpy.unique(codes)  # the chromosomes that hold a site: the rows of the others are not read
        self.methylated = numpy.zeros(len(keys), dtype=numpy.int64)
        self.reads = numpy.zeros(len(keys), dtype=numpy.int64)

    def add_sample(self, handle, rows_at_a_time: int | None = None) -> tuple[int, int]:
        """Add one gzip sample file; return (its rows on the chromosomes of the sites, those that are a site).

        A row of those chromosomes that is not a plus-strand ``CpG`` row, a level that is not a count
        of reads, or a site listed twice in the file stops the read.
        """
        seen = numpy.zeros(len(self.keys), dtype=bool)
        listed = 0
        reader = pandas.read_csv(
            handle,
            sep="\t",
            header=None,
            names=list(methylation_windows.COLUMNS),
            dtype=methylation_windows.COLUMNS,
            compression="gzip",
            chunksize=rows_at_a_time or ROWS_AT_A_TIME,
        )
        for chunk in reader:
            codes = chromosome_codes(chunk["chrom"].str.removeprefix("chr").where(chunk["chrom"].str.startswith("chr"), ""))
            wanted = numpy.isin(codes, self.codes)
            if not wanted.any():
                continue
            rows, codes = chunk[wanted], codes[wanted]
            for column, value in (("strand", "+"), ("context", "CpG")):
                other = sorted(set(rows[column]) - {value})
                if other:
                    msg = f"rows with {column} {other}: expected only {value!r}"
                    raise ValueError(msg)
            positions = rows["pos"].to_numpy()
            if (positions < 0).any() or (positions >= 1 << POSITION_BITS).any():
                msg = "a position below 0, or too large to be one"
                raise ValueError(msg)
            depth = rows["depth"].to_numpy()
            methylated = methylation_windows.methylated_reads(rows["level"].to_numpy(), depth)
            listed += len(rows)
            keys = site_keys(codes, positions)
            place = numpy.searchsorted(self.keys, keys)
            found = place < len(self.keys)
            found[found] = self.keys[place[found]] == keys[found]
            target = self.order[place[found]]
            if numpy.unique(target).size != target.size or seen[target].any():
                msg = "a site is listed more than once"
                raise ValueError(msg)
            seen[target] = True
            self.methylated[target] += methylated[found]
            self.reads[target] += depth[found]
        return listed, int(seen.sum())


def run(
    data_root: Path,
    samples: str = "a",
    chromosomes=None,
    report=print,
    out_dir: Path | None = None,
    n_donors: int = methylation_windows.N_DONORS,
) -> Path:
    """Write the methylated reads and the reads of every site of ``samples`` on GRCh38; return the path.

    ``chromosomes`` and ``out_dir`` are for trials: with ``out_dir`` the table is written there, under
    the same name, so a trial on some chromosomes cannot replace the table of all of them. The sample
    files are read to their end whatever the chromosomes.
    """
    data_root = Path(data_root)
    if chromosomes is not None and out_dir is None:
        msg = "a run on some chromosomes needs out_dir: it must not replace the table of every chromosome"
        raise ValueError(msg)
    source = regions.methylation_cpg_sites_grch38(data_root, samples)
    archive_path = regions.methylation_archive(data_root)
    for needed, writer in ((source, "ud methylation-liftover writes it"), (archive_path, "the sample files of GSE222340")):
        if not needed.is_file():
            msg = f"{needed} is missing ({writer})"
            raise FileNotFoundError(msg)
    wanted = None
    if chromosomes is not None:
        wanted = [str(c) for c in chromosomes]
        unknown = [c for c in wanted if c not in regions.CHROMOSOMES]
        if unknown or not wanted:
            msg = f"chromosomes must be among {', '.join(regions.CHROMOSOMES)}, got {', '.join(unknown) or 'none'}"
            raise ValueError(msg)

    sites = read_sites(source, wanted)
    report(f"{len(sites)} sites in {source.name}")
    sums = Sums(sites["chm13_chromosome"], sites["chm13_position"])
    with tarfile.open(archive_path) as archive:
        group = samples_of_group(methylation_windows.samples_of(archive.getnames(), n_donors), samples)
        for row in group.itertuples():
            try:
                listed, found = sums.add_sample(archive.extractfile(row.file))
            except ValueError as error:
                msg = f"{row.file}: {error}"
                raise ValueError(msg) from error
            report(f"{row.sample}: {listed} CpGs listed on the chromosomes of the sites, {found} of them sites of the table")

    differ = sums.reads != sites["reads"].to_numpy()
    if differ.any():
        first = sites.iloc[int(numpy.flatnonzero(differ)[0])]
        msg = (
            f"the reads of the {len(group)} samples do not add up to the reads of {source.name} at {int(differ.sum())} of "
            f"{len(sites)} sites (the first: chromosome {first['chromosome']}, position {first['position']}, "
            f"{int(sums.reads[numpy.flatnonzero(differ)[0]])} against {int(first['reads'])}); nothing was written"
        )
        raise ValueError(msg)
    if (sums.methylated > sums.reads).any():
        msg = "a site has more methylated reads than reads"
        raise RuntimeError(msg)

    table = pandas.DataFrame(
        {"chromosome": sites["chromosome"], "position": sites["position"], "methylated_reads": sums.methylated, "reads": sums.reads}
    )[list(COLUMNS)]
    path = regions.methylation_pooled_reads(data_root, samples)
    path = path if out_dir is None else Path(out_dir) / path.name
    path.parent.mkdir(parents=True, exist_ok=True)
    partial = path.with_name(path.name + ".partial")
    try:
        table.to_csv(partial, index=False, lineterminator="\n")
        partial.replace(path)
    finally:
        partial.unlink(missing_ok=True)
    total, methylated = int(sums.reads.sum()), int(sums.methylated.sum())
    share = f"{methylated / total:.4f}" if total else "no reads"
    report(
        f"{len(group)} samples, {len(sites)} sites, {int((sums.reads > 0).sum())} with reads: "
        f"{methylated} methylated reads of {total} ({share}); the reads are those of {source.name} at every site"
    )
    return path
