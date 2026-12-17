"""Lift the CpG sites of the methylation table from T2T-CHM13 to GRCh38 (docs/deSenaMethylation/methylation_data.md).

``methylation_CpGsites_{ab,a,b}_CHM13.csv`` (``ud methylation-cpg-sites``) have one row per CpG, at
the position the sample files give it on T2T-CHM13: the same sites in the three, with the values
of all 20 samples, of time point ``a`` and of time point ``b``. The sites are lifted once. The alignments of the pipeline are on GRCh38. The
``liftOver`` program and the T2T consortium's chain file ``chm13v2-grch38.chain`` in
``<data root>/methylation_coordinates/liftover_data/`` carry the sites over. That chain is
one-to-one (no base of either genome is used twice) and pairs each chromosome with itself only
(user's decision, 2026-12-15).

1. Each CpG is written as a two-base BED interval, its C and its G, named by its row number. The
   pair is lifted, not the single position: where the chain is inverted the pair lands on the same
   CpG of the other strand, and its lower coordinate is the C of the GRCh38 plus strand.
2. ``liftOver`` runs with its default rule: the whole interval must map.
3. A lifted site is kept if it lands on chromosomes 1-22, X or Y, is still two adjacent bases, holds
   ``CG`` in the installed GRCh38 genome, and no other site is lifted onto either of its two bases.

Every position is 0-based on the plus strand, as in the sample files, in BED and in the coordinate
tables of the pipeline. The ``CG`` check is what shows that: with positions shifted by one, almost
no site would pass, and the run stops, writing nothing, when fewer than ``min_cpg_share`` of the
lifted sites pass.

Written: ``methylation_CpGsites_{ab,a,b}_GRCh38.csv`` beside the CHM13 tables, sorted by GRCh38
chromosome and position, the same sites in the three; in ``liftover_data/``, what ``liftOver`` could
not map, with its reason (one file: it holds no value), and for each table the sites it mapped that
a check dropped, with where they landed; and ``methylation_liftover_summary.csv`` in
``results/tables/deSenaMethylation/``, one row per CHM13 chromosome and a total. Each file is written under a ``.partial`` name
and renamed when all of them are complete.
"""

from __future__ import annotations

import subprocess
import tempfile
from pathlib import Path
from typing import Callable

import numpy
import pandas

from estimating_ud import regions

SITE_DTYPES = {
    "chromosome": "category",  # read as text: 33.9 million sites, so the names are kept once, not once per row
    "position": "int64",
    "samples_with_reads": "int64",
    "min_reads": "int64",
    "reads": "int64",
    "methylation": "float64",
}
VALUE_COLUMNS = ("samples_with_reads", "min_reads", "reads", "methylation")
GRCH38_COLUMNS = ("chromosome", "position", "chm13_chromosome", "chm13_position", "strand", *VALUE_COLUMNS)
DROPPED_COLUMNS = ("chm13_chromosome", "chm13_position", "outcome", "sequence", "start", "end", "strand", *VALUE_COLUMNS)
SUMMARY_NAME = "methylation_liftover_summary.csv"
ROWS_AT_A_TIME = 2_000_000

# what became of a site; the order is the order of the checks
UNMAPPED, OTHER_SEQUENCE, NOT_ADJACENT, NOT_CPG, COLLISION, KEPT = range(6)
STATUS_COLUMNS = {
    UNMAPPED: "unmapped",
    OTHER_SEQUENCE: "other_sequence",
    NOT_ADJACENT: "not_adjacent",
    NOT_CPG: "not_cpg_in_grch38",
    COLLISION: "collision",
    KEPT: "kept",
}
MIN_CPG_SHARE = 0.9
C, G = ord("C"), ord("G")
NO_CHROMOSOME = -1  # in place of the index in regions.CHROMOSOMES


def read_sites(path: Path, chromosomes=None) -> pandas.DataFrame:
    """The CHM13 table, optionally only some chromosomes; the index is the name of a site in the BED file."""
    header = pandas.read_csv(path, nrows=0)
    missing = [column for column in SITE_DTYPES if column not in header.columns]
    if missing:
        msg = f"{Path(path).name} has no column {', '.join(missing)}"
        raise ValueError(msg)
    if chromosomes is None:
        sites = pandas.read_csv(path, dtype=SITE_DTYPES, usecols=list(SITE_DTYPES))
    else:
        wanted = [str(c) for c in chromosomes]
        chunks = pandas.read_csv(path, dtype={**SITE_DTYPES, "chromosome": "str"}, usecols=list(SITE_DTYPES), chunksize=ROWS_AT_A_TIME)
        sites = pandas.concat([chunk[chunk["chromosome"].isin(wanted)] for chunk in chunks], ignore_index=True)
        sites["chromosome"] = sites["chromosome"].astype("category")
    if sites.empty:
        msg = f"no CpG site in {Path(path).name} for the chromosomes asked"
        raise ValueError(msg)
    return sites[list(SITE_DTYPES)].reset_index(drop=True)


def write_bed(sites: pandas.DataFrame, path: Path) -> None:
    """One BED line per site: the C and the G, plus strand, named by the row number."""
    for first in range(0, len(sites), ROWS_AT_A_TIME):
        part = sites.iloc[first : first + ROWS_AT_A_TIME]
        bed = pandas.DataFrame(
            {
                "chrom": "chr" + part["chromosome"].astype(str),
                "start": part["position"],
                "end": part["position"] + 2,
                "name": part.index,
                "score": 0,
                "strand": "+",
            }
        )
        bed.to_csv(path, sep="\t", header=False, index=False, lineterminator="\n", mode="a" if first else "w")


def run_liftover(program: Path, chain: Path, bed: Path, lifted: Path, unmapped: Path) -> None:
    """``liftOver bed chain lifted unmapped``; its own messages are shown only if it fails."""
    done = subprocess.run(
        [str(program), str(bed), str(chain), str(lifted), str(unmapped)], capture_output=True, text=True, check=False
    )
    if done.returncode != 0:
        msg = f"liftOver stopped with status {done.returncode}: {done.stderr.strip() or done.stdout.strip()}"
        raise RuntimeError(msg)


def read_lifted(path: Path) -> pandas.DataFrame:
    """The lifted BED file: chrom, start, end, name (the row number of the site) and strand."""
    names = ["chrom", "start", "end", "name", "score", "strand"]
    dtypes = {"chrom": "category", "start": "int64", "end": "int64", "name": "int64", "strand": "category"}
    lifted = pandas.read_csv(path, sep="\t", header=None, names=names, dtype=dtypes, usecols=list(dtypes))
    if lifted["name"].duplicated().any():
        msg = "liftOver gave more than one place to a site"
        raise ValueError(msg)
    return lifted


def read_unmapped(path: Path) -> pandas.DataFrame:
    """What liftOver did not map: name (the row number of the site) and its reason.

    The file holds, for every such record, a ``#`` line with the reason and then the record.
    """
    names, reasons = [], []
    reason = None
    with Path(path).open() as lines:
        for line in lines:
            if line.startswith("#"):
                reason = line[1:].strip()
                continue
            fields = line.split("\t")
            if len(fields) < 4 or reason is None:
                msg = f"cannot read the unmapped record {line.strip()!r}"
                raise ValueError(msg)
            names.append(int(fields[3]))
            reasons.append(reason)
    return pandas.DataFrame({"name": numpy.array(names, dtype=numpy.int64), "reason": pandas.Categorical(reasons)})


def is_cpg(sequence: numpy.ndarray, positions: numpy.ndarray) -> numpy.ndarray:
    """Whether ``sequence`` (upper-case bytes as numbers) holds C at each position and G right after."""
    positions = numpy.asarray(positions, dtype=numpy.int64)
    inside = (positions >= 0) & (positions + 1 < len(sequence))
    found = numpy.zeros(len(positions), dtype=bool)
    at = positions[inside]
    found[inside] = (sequence[at] == C) & (sequence[at + 1] == G)
    return found


def open_grch38(data_root: Path) -> Callable[[str], numpy.ndarray]:
    """Function giving one chromosome of the installed Human genome, plus strand, as upper-case bytes."""
    import cogent3_h5seqs
    from ensembl_tui import _genome as eti_genome

    from estimating_ud import triplet_coords

    _, genome_name, config = triplet_coords.open_install(Path(data_root) / "install")
    path = Path(config.installed_genome(species=genome_name)) / eti_genome.SEQ_STORE_NAME
    store = cogent3_h5seqs.load_seqs_data_unaligned(path, mode="r")
    return lambda seqid: numpy.frombuffer(bytes(store.get_seq_bytes(seqid=str(seqid))).upper(), dtype=numpy.uint8)


def chromosome_index(names) -> numpy.ndarray:
    """Index in ``regions.CHROMOSOMES`` of each name, ``NO_CHROMOSOME`` for any other sequence."""
    index = {name: i for i, name in enumerate(regions.CHROMOSOMES)}
    return numpy.array([index.get(name, NO_CHROMOSOME) for name in names], dtype=numpy.int8)


def classify(sites: pandas.DataFrame, lifted: pandas.DataFrame, genome: Callable[[str], numpy.ndarray]):
    """(status, GRCh38 chromosome, GRCh38 position, minus strand) of every site, in the order of ``sites``.

    The chromosome is its index in ``regions.CHROMOSOMES``, ``NO_CHROMOSOME`` for a site that was not
    mapped or landed on another sequence; the position is -1 for a site that was not mapped.
    """
    n = len(sites)
    status = numpy.full(n, UNMAPPED, dtype=numpy.int8)
    chromosome = numpy.full(n, NO_CHROMOSOME, dtype=numpy.int8)
    position = numpy.full(n, -1, dtype=numpy.int64)
    minus = numpy.zeros(n, dtype=bool)

    rows = lifted["name"].to_numpy()
    if len(rows) and (rows.min() < 0 or rows.max() >= n):
        msg = "liftOver returned a site that was not given to it"
        raise ValueError(msg)
    sequences = lifted["chrom"].cat.categories
    of_sequence = chromosome_index([name.removeprefix("chr") if name.startswith("chr") else "" for name in sequences])
    target = of_sequence[lifted["chrom"].cat.codes.to_numpy()]
    chromosome[rows] = target
    position[rows] = lifted["start"].to_numpy()
    minus[rows] = (lifted["strand"] == "-").to_numpy()

    adjacent = (lifted["end"] - lifted["start"]).to_numpy() == 2
    status[rows] = numpy.where(target == NO_CHROMOSOME, OTHER_SEQUENCE, numpy.where(~adjacent, NOT_ADJACENT, KEPT))

    for code, name in enumerate(regions.CHROMOSOMES):
        candidates = numpy.flatnonzero((status == KEPT) & (chromosome == code))
        if not len(candidates):
            continue
        found = is_cpg(genome(name), position[candidates])
        status[candidates[~found]] = NOT_CPG

    # Each lifted site lands on two bases of GRCh38: its start and the last base of its interval (the
    # same as start + 1 unless bases came between the C and the G). A site that passed the checks
    # above is dropped when another lifted site, kept or not, lands on either of its two bases.
    on_chromosome = numpy.flatnonzero(target != NO_CHROMOSOME)
    start = lifted["start"].to_numpy()[on_chromosome]
    last = lifted["end"].to_numpy()[on_chromosome] - 1
    place = target[on_chromosome].astype(numpy.int64) << 40
    shared = pandas.Series(numpy.concatenate([place | start, place | last])).duplicated(keep=False).to_numpy()
    shared = shared[: len(on_chromosome)] | shared[len(on_chromosome) :]
    collided = rows[on_chromosome[shared]]
    status[collided[status[collided] == KEPT]] = COLLISION
    return status, chromosome, position, minus


def cpg_share(status: numpy.ndarray) -> float:
    """Among the sites lifted to two adjacent bases of chromosomes 1-22, X, Y: the share that is CG in GRCh38."""
    checked = numpy.isin(status, (NOT_CPG, COLLISION, KEPT)).sum()
    return float((numpy.isin(status, (COLLISION, KEPT))).sum() / checked) if checked else float("nan")


def grch38_table(sites, status, chromosome, position, minus) -> pandas.DataFrame:
    """The kept sites on GRCh38, sorted by chromosome (1-22, X, Y) and position."""
    kept = numpy.flatnonzero(status == KEPT)
    kept = kept[numpy.lexsort((position[kept], chromosome[kept]))]
    table = pandas.DataFrame(
        {
            "chromosome": pandas.Categorical.from_codes(chromosome[kept], categories=list(regions.CHROMOSOMES)),
            "position": position[kept],
            "chm13_chromosome": sites["chromosome"].array.take(kept),
            "chm13_position": sites["position"].to_numpy()[kept],
            "strand": pandas.Categorical.from_codes(minus[kept].astype(numpy.int8), categories=["+", "-"]),
            **{column: sites[column].to_numpy()[kept] for column in VALUE_COLUMNS},
        }
    )
    return table[list(GRCH38_COLUMNS)]


def dropped_table(sites, lifted, status) -> pandas.DataFrame:
    """The sites liftOver mapped and a check dropped, in the order of ``sites``, with where they landed."""
    lifted = lifted.sort_values("name", kind="stable", ignore_index=True)
    lifted = lifted[status[lifted["name"].to_numpy()] != KEPT]
    rows = lifted["name"].to_numpy()
    table = pandas.DataFrame(
        {
            "chm13_chromosome": sites["chromosome"].array.take(rows),
            "chm13_position": sites["position"].to_numpy()[rows],
            "outcome": pandas.Categorical.from_codes(status[rows], categories=[STATUS_COLUMNS[code] for code in sorted(STATUS_COLUMNS)]),
            "sequence": lifted["chrom"].to_numpy(),  # as liftOver names it: chr1, chr22_KI270731v1_random
            "start": lifted["start"].to_numpy(),
            "end": lifted["end"].to_numpy(),
            "strand": lifted["strand"].to_numpy(),
            **{column: sites[column].to_numpy()[rows] for column in VALUE_COLUMNS},
        }
    )
    return table[list(DROPPED_COLUMNS)]


def slug(reason: str) -> str:
    return "unmapped_" + "_".join(reason.lower().split())


def summary_table(sites, status, chromosome, minus, unmapped: pandas.DataFrame) -> pandas.DataFrame:
    """Per CHM13 chromosome, and in total: what became of its sites, and the share that is CG in GRCh38.

    The shares are over the sites that reached the ``CG`` check (``not_cpg_in_grch38``, ``collision``
    and ``kept``), all of them and those of each strand; empty where no site reached it.
    """
    names = list(sites["chromosome"].cat.categories)
    source = sites["chromosome"].cat.codes.to_numpy()
    frame = pandas.DataFrame({"source": source, "status": status})
    counts = frame.groupby(["source", "status"]).size().unstack(fill_value=0)
    counts = counts.reindex(columns=list(STATUS_COLUMNS), fill_value=0).rename(columns=STATUS_COLUMNS)

    reasons = pandas.DataFrame({"source": source[unmapped["name"].to_numpy()], "reason": unmapped["reason"].astype(str).map(slug)})
    by_reason = reasons.groupby(["source", "reason"]).size().unstack(fill_value=0)

    kept = status == KEPT
    extra = pandas.DataFrame(
        {
            "source": source[kept],
            "kept_on_another_chromosome": chromosome[kept] != chromosome_index(names)[source[kept]],
            "kept_on_minus_strand": minus[kept],
        }
    ).groupby("source").sum()

    checked = numpy.isin(status, (NOT_CPG, COLLISION, KEPT))
    of_strand = pandas.DataFrame(
        {
            "source": source[checked],
            "minus_strand_checked": minus[checked],
            "minus_strand_cg": minus[checked] & (status[checked] != NOT_CPG),
        }
    ).groupby("source").sum()

    table = pandas.concat([counts, by_reason, extra, of_strand], axis=1).fillna(0).astype("int64")
    table.index = [names[code] for code in table.index]
    order = [c for c in regions.CHROMOSOMES if c in table.index] + sorted(set(table.index) - set(regions.CHROMOSOMES))
    table = table.reindex(order)
    table.insert(0, "listed", table[list(STATUS_COLUMNS.values())].sum(axis=1))
    table.insert(1, "lifted", table["listed"] - table["unmapped"])
    table.loc["all"] = table.sum()

    reached = table[["not_cpg_in_grch38", "collision", "kept"]].sum(axis=1)
    found = table["collision"] + table["kept"]
    plus = reached - table["minus_strand_checked"]
    table["cg_share"] = (found / reached).where(reached > 0)
    table["cg_share_plus_strand"] = ((found - table["minus_strand_cg"]) / plus).where(plus > 0)
    table["cg_share_minus_strand"] = (table["minus_strand_cg"] / table["minus_strand_checked"]).where(table["minus_strand_checked"] > 0)
    return table.rename_axis("chm13_chromosome").reset_index()


def same_sites(first: pandas.DataFrame, other: pandas.DataFrame) -> bool:
    """Whether two tables of sites list the same chromosomes and positions, in the same order."""
    return (
        len(first) == len(other)
        and numpy.array_equal(first["position"].to_numpy(), other["position"].to_numpy())
        and list(first["chromosome"].cat.categories) == list(other["chromosome"].cat.categories)
        and numpy.array_equal(first["chromosome"].cat.codes.to_numpy(), other["chromosome"].cat.codes.to_numpy())
    )


def run(
    data_root: Path,
    tables_dir: Path,
    samples=tuple(regions.METHYLATION_SITE_SAMPLES),
    chromosomes=None,
    report=print,
    lift: Callable[[Path, Path, Path], None] | None = None,
    genome: Callable[[str], numpy.ndarray] | None = None,
    min_cpg_share: float = MIN_CPG_SHARE,
    out_dir: Path | None = None,
) -> list[Path]:
    """Write the GRCh38 table and the dropped sites of each table of ``samples``, the unmapped records and the summary.

    Returns their paths. ``samples`` names the CHM13 tables (``ab``, ``a``, ``b``): the sites of the
    first are lifted, and the others must list the same sites in the same order, so that the
    tables on GRCh38 hold the same sites too. ``chromosomes`` (CHM13 names) and ``out_dir`` are for
    trials: with ``out_dir`` the files are written there, under the same names, so a trial on some
    chromosomes cannot replace the tables of all of them. ``lift(bed, lifted, unmapped)`` and
    ``genome(chromosome)`` replace the liftOver program and the installed genome in the tests.
    """
    data_root = Path(data_root)
    samples = list(samples)
    if chromosomes is not None and out_dir is None:
        msg = "a run on some chromosomes needs out_dir: it must not replace the tables of every chromosome"
        raise ValueError(msg)
    sources = {name: regions.methylation_cpg_sites(data_root, name) for name in samples}
    absent = [path.name for path in sources.values() if not path.is_file()]
    if not samples or absent:
        msg = f"no table of CpG sites: {', '.join(absent) or 'no samples asked'} (ud methylation-cpg-sites writes them)"
        raise FileNotFoundError(msg)
    if lift is None:
        program, chain = regions.methylation_liftover_program(data_root), regions.methylation_chain(data_root)
        for needed in (program, chain):
            if not needed.is_file():
                msg = f"{needed} is missing"
                raise FileNotFoundError(msg)

        def lift(bed: Path, lifted: Path, unmapped: Path) -> None:
            run_liftover(program, chain, bed, lifted, unmapped)

    genome = genome or open_grch38(data_root)

    sites = read_sites(sources[samples[0]], chromosomes)
    report(f"{len(sites)} CpG sites on T2T-CHM13")
    with tempfile.TemporaryDirectory(prefix="methylation_liftover_") as folder:
        bed, lifted_path, unmapped_path = (Path(folder) / name for name in ("sites.bed", "lifted.bed", "unmapped.bed"))
        write_bed(sites, bed)
        lift(bed, lifted_path, unmapped_path)
        lifted = read_lifted(lifted_path)
        unmapped = read_unmapped(unmapped_path)
        unmapped_text = unmapped_path.read_bytes()
    if len(lifted) + len(unmapped) != len(sites) or numpy.intersect1d(lifted["name"], unmapped["name"]).size:
        msg = f"liftOver returned {len(lifted)} lifted and {len(unmapped)} unmapped records for {len(sites)} sites"
        raise ValueError(msg)
    report(f"liftOver mapped {len(lifted)} and left {len(unmapped)}")

    status, chromosome, position, minus = classify(sites, lifted, genome)
    share = cpg_share(status)
    report(f"{share:.4%} of the sites lifted to chromosomes 1-22, X, Y are CG in GRCh38")
    if not share >= min_cpg_share:
        msg = (
            f"only {share:.2%} of the lifted sites are CG in GRCh38, under the {min_cpg_share:.0%} asked: "
            "the positions are probably shifted, nothing was written"
        )
        raise ValueError(msg)

    summary = summary_table(sites, status, chromosome, minus, unmapped)
    total = summary.iloc[-1]
    report(
        f"CG share on the plus strand {total['cg_share_plus_strand']:.4%}, "
        f"on the minus strand {total['cg_share_minus_strand']:.4%} ({total['minus_strand_checked']:.0f} sites)"
    )

    written = []  # (the .partial file, the name it gets once every file is complete)

    def partial_of(path: Path) -> Path:
        path = path if out_dir is None else Path(out_dir) / path.name
        path.parent.mkdir(parents=True, exist_ok=True)
        written.append((path.with_name(path.name + ".partial"), path))
        return written[-1][0]

    try:
        for name in samples:
            # one table of values at a time: the sites were read with the first
            values = sites if name == samples[0] else read_sites(sources[name], chromosomes)
            if not same_sites(sites, values):
                msg = f"{sources[name].name} does not list the sites of {sources[samples[0]].name}, in its order"
                raise ValueError(msg)
            table = grch38_table(values, status, chromosome, position, minus)
            table.to_csv(partial_of(regions.methylation_cpg_sites_grch38(data_root, name)), index=False, lineterminator="\n")
            dropped = dropped_table(values, lifted, status)
            dropped.to_csv(partial_of(regions.methylation_liftover_dropped(data_root, name)), index=False, lineterminator="\n")
            report(f"{name}: {len(table)} sites kept on GRCh38, {len(dropped)} mapped and dropped")
        partial_of(regions.methylation_liftover_unmapped(data_root)).write_bytes(unmapped_text)
        summary.to_csv(partial_of(Path(tables_dir) / SUMMARY_NAME), index=False, lineterminator="\n")
        for partial, path in written:
            partial.replace(path)
    finally:
        for partial, _ in written:
            partial.unlink(missing_ok=True)
    return [path for _, path in written]
