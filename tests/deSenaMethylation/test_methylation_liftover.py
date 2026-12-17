"""Tests of ``ud methylation-liftover`` on made-up sites, a made-up lift and a made-up genome (no real data)."""

import os
from pathlib import Path

import numpy
import pandas
import pytest
from click.testing import CliRunner

from estimating_ud import regions
from estimating_ud.cli import main
from estimating_ud.deSenaMethylation import methylation_liftover as ml

# CHM13 (chromosome, position) -> where the made-up lift puts the pair: (sequence, start, end, strand), or a reason
LIFT = {
    ("22", 10): ("chr22", 110, 112, "+"),  # kept
    ("22", 20): ("chr22", 200, 202, "-"),  # kept, from an inverted chain: 200 is the C of the plus strand
    ("22", 30): "Deleted in new",
    ("22", 40): ("chr22_KI270731v1_random", 5, 7, "+"),
    ("22", 50): ("chr22", 250, 253, "+"),  # a base between the two in GRCh38
    ("22", 60): ("chr22", 300, 302, "+"),  # TG in GRCh38
    ("22", 70): ("chr21", 400, 402, "+"),  # with 21:5, two sites on one position
    ("22", 90): ("chr22", 5, 7, "+"),  # kept, before 22:10 in GRCh38
    ("21", 5): ("chr21", 400, 402, "+"),
    ("21", 80): ("chr1", 50, 52, "-"),  # kept, on another chromosome
    ("21", 95): "Partially deleted in new",
    ("X", 7): ("chrX", 7, 9, "+"),  # kept; lower case in the genome
    ("X", 99): ("chrX", 99, 101, "+"),  # past the end of the made-up X
}
KEPT = [("1", 50, "21", 80, "-"), ("22", 5, "22", 90, "+"), ("22", 110, "22", 10, "+"), ("22", 200, "22", 20, "-"), ("X", 7, "X", 7, "+")]
NAMES = {"dtype": {"chromosome": str, "chm13_chromosome": str}}  # without it pandas reads 1-22 as numbers


def genome_of(cg, lengths, other=()):
    """Function giving each chromosome as upper-case bytes: A everywhere, CG at the (name, start) of ``cg``."""
    sequences = {name: bytearray(b"A" * length) for name, length in lengths.items()}
    for name, start in cg:
        sequences[name][start : start + 2] = b"CG"
    for name, start, bases in other:
        sequences[name][start : start + len(bases)] = bases
    return lambda name: numpy.frombuffer(bytes(sequences[str(name)]).upper(), dtype=numpy.uint8)


def made_up_genome():
    return genome_of(
        cg=[("1", 50), ("22", 5), ("22", 110), ("22", 200), ("22", 250), ("21", 400)],
        lengths={"1": 500, "21": 500, "22": 500, "X": 100},
        other=[("22", 300, b"TG"), ("X", 7, b"cg")],  # the store holds soft-masked sequence; open_grch38 gives upper case
    )


def lift_from(mapping):
    """What liftOver writes: the lifted records in the order given, and each unmapped one under its reason."""

    def lift(bed: Path, lifted: Path, unmapped: Path) -> None:
        with open(bed) as records, open(lifted, "w") as mapped, open(unmapped, "w") as not_mapped:
            for record in records:
                chrom, start, end, name, score, strand = record.rstrip("\n").split("\t")
                assert (int(end) - int(start), score, strand) == (2, "0", "+")
                result = mapping[chrom.removeprefix("chr"), int(start)]
                if isinstance(result, str):
                    not_mapped.write(f"#{result}\n{record}")
                else:
                    mapped.write("\t".join(map(str, [*result[:3], name, score, result[3]])) + "\n")

    return lift


made_up_lift = lift_from(LIFT)


GROUPS = {"ab": (20, 100, 13), "a": (10, 200, 17), "b": (10, 300, 19)}  # samples, reads of the first site, divisor


def write_sites(data_root, keys=tuple(LIFT)):
    """The three CHM13 tables, on the same sites; each site and table gets values of its own, so that a row
    that moved, or the values of another table, show. Returns the table of all 20 samples."""
    tables = {}
    for samples, (n, reads, divisor) in GROUPS.items():
        rows = [
            {"chromosome": c, "position": p, "samples_with_reads": n, "min_reads": i, "reads": reads + i, "methylation": (i + 1) / divisor}
            for i, (c, p) in enumerate(keys)
        ]
        table = pandas.DataFrame(rows)
        table.loc[table["position"] == 90, "methylation"] = numpy.nan  # a site without a value is lifted too
        path = regions.methylation_cpg_sites(data_root, samples)
        path.parent.mkdir(parents=True, exist_ok=True)
        table.to_csv(path, index=False)
        tables[samples] = table
    return tables["ab"]


def lift_over(tmp_path, **kwargs):
    """The files of one run by what they are: ``ab``, ``a``, ``b`` (the GRCh38 tables), ``<samples>_dropped``,
    ``unmapped`` and ``summary``; ``paths`` is what the run returned."""
    # 7 of the 9 made-up sites that reach the check are CG, under the 90% the stage asks for by default
    kwargs = {"lift": made_up_lift, "genome": made_up_genome(), "report": lambda message: None, "min_cpg_share": 0.7, **kwargs}
    paths = ml.run(tmp_path, tmp_path / "tables", **kwargs)
    found = {"paths": paths}
    for path in paths:
        name = path.name.removeprefix("methylation_CpGsites_").removeprefix("methylation_liftover_")
        for ending, key in (("_GRCh38.csv", "{}"), ("_CHM13_dropped.csv", "{}_dropped"), ("CHM13_unmapped.bed", "unmapped"), ("summary.csv", "summary")):
            if name.endswith(ending):
                found[key.format(name.removesuffix(ending))] = path
    return found


def outputs(tmp_path, samples=tuple(GROUPS)):
    """Where a run on the whole table writes, in the order the run returns."""
    of_tables = [f(tmp_path, name) for name in samples for f in (regions.methylation_cpg_sites_grch38, regions.methylation_liftover_dropped)]
    return [*of_tables, regions.methylation_liftover_unmapped(tmp_path), tmp_path / "tables" / "methylation_liftover_summary.csv"]


def places(table):
    columns = ["chromosome", "position", "chm13_chromosome", "chm13_position", "strand"]
    return list(table[columns].itertuples(index=False, name=None))


def test_paths_of_the_liftover(tmp_path):
    top = tmp_path / "methylation_coordinates"
    folder = top / "intermediate_files"
    assert regions.methylation_cpg_sites(tmp_path, "ab") == folder / "methylation_CpGsites_ab_CHM13.csv"
    assert regions.methylation_cpg_sites_grch38(tmp_path, "ab") == folder / "methylation_CpGsites_ab_GRCh38.csv"
    assert regions.methylation_cpg_sites_grch38(tmp_path, "a") == folder / "methylation_CpGsites_a_GRCh38.csv"
    assert regions.methylation_cpg_sites_grch38(tmp_path, "b") == folder / "methylation_CpGsites_b_GRCh38.csv"
    with pytest.raises(ValueError, match="one of ab, a, b"):
        regions.methylation_cpg_sites(tmp_path, "both")
    assert regions.methylation_liftover_program(tmp_path) == top / "liftover_data" / "liftOver"
    assert regions.methylation_chain(tmp_path) == top / "liftover_data" / "chm13v2-grch38.chain"
    assert regions.methylation_liftover_unmapped(tmp_path) == top / "liftover_data" / "methylation_CpGsites_CHM13_unmapped.bed"
    assert regions.methylation_liftover_dropped(tmp_path, "a") == top / "liftover_data" / "methylation_CpGsites_a_CHM13_dropped.csv"


def test_bed_has_the_c_and_the_g_of_each_site(tmp_path):
    sites = pandas.DataFrame({"chromosome": ["22", "X"], "position": [10, 7]})
    ml.write_bed(sites, tmp_path / "sites.bed")
    assert (tmp_path / "sites.bed").read_text() == "chr22\t10\t12\t0\t0\t+\nchrX\t7\t9\t1\t0\t+\n"


def test_is_cpg_reads_the_two_bases_and_nothing_past_the_ends():
    sequence = numpy.frombuffer(b"CGACGTC", dtype=numpy.uint8)
    assert ml.is_cpg(sequence, [0, 1, 3, 4, 6, 7, -1, 40]).tolist() == [True, False, True, False, False, False, False, False]


def test_kept_sites_are_on_grch38_with_their_values(tmp_path):
    sites = write_sites(tmp_path)
    files = lift_over(tmp_path)
    assert files["paths"] == outputs(tmp_path)
    table = pandas.read_csv(files["ab"], **NAMES)
    assert list(table.columns) == list(ml.GRCH38_COLUMNS)
    assert places(table) == KEPT  # sorted by GRCh38 chromosome and position, not by where the site was on CHM13

    source = sites.astype({"chromosome": str}).set_index(["chromosome", "position"])
    for row in table.itertuples(index=False):
        before = source.loc[(row.chm13_chromosome, row.chm13_position)]
        assert (row.samples_with_reads, row.min_reads, row.reads) == (before.samples_with_reads, before.min_reads, before.reads)
        assert row.methylation == before.methylation or (numpy.isnan(row.methylation) and numpy.isnan(before.methylation))
    assert numpy.isnan(table.loc[table["chm13_position"] == 90, "methylation"]).all()


def test_the_three_tables_hold_the_same_sites_with_their_own_values(tmp_path):
    write_sites(tmp_path)
    files = lift_over(tmp_path)
    for samples, (n, reads, divisor) in GROUPS.items():
        table = pandas.read_csv(files[samples], **NAMES)
        assert places(table) == KEPT
        assert table["samples_with_reads"].tolist() == [n] * 5
        # the row numbers of the kept sites in the CHM13 tables: 21:80, 22:90, 22:10, 22:20, X:7
        assert table["reads"].tolist() == [reads + i for i in (9, 7, 0, 1, 11)]
        expected = [10 / divisor, numpy.nan, 1 / divisor, 2 / divisor, 12 / divisor]
        assert table["methylation"].to_numpy() == pytest.approx(expected, rel=1e-15, nan_ok=True)
        dropped = pandas.read_csv(files[f"{samples}_dropped"])
        assert dropped["chm13_position"].tolist() == [40, 50, 60, 70, 5, 99]
        assert dropped["reads"].tolist() == [reads + i for i in (3, 4, 5, 6, 8, 12)]


def test_one_table_can_be_lifted_alone(tmp_path):
    write_sites(tmp_path)
    files = lift_over(tmp_path, samples=("a",))
    assert files["paths"] == outputs(tmp_path, samples=("a",))
    assert places(pandas.read_csv(files["a"], **NAMES)) == KEPT


def test_tables_that_do_not_list_the_same_sites_are_refused(tmp_path):
    write_sites(tmp_path)
    path = regions.methylation_cpg_sites(tmp_path, "b")
    table = pandas.read_csv(path, dtype={"chromosome": str})
    for change in (table.iloc[:-1], table.iloc[::-1], table.assign(position=table["position"] + (table.index == 4))):
        change.to_csv(path, index=False)
        with pytest.raises(ValueError, match="methylation_CpGsites_b_CHM13.csv does not list the sites of methylation_CpGsites_ab_CHM13.csv"):
            lift_over(tmp_path)
        assert not any(path.exists() for path in outputs(tmp_path))
        assert not list(tmp_path.rglob("*.partial"))
    regions.methylation_cpg_sites(tmp_path, "a").unlink()
    with pytest.raises(FileNotFoundError, match="methylation_CpGsites_a_CHM13.csv"):
        lift_over(tmp_path)


def test_no_partial_file_is_left(tmp_path):
    write_sites(tmp_path)
    paths = lift_over(tmp_path)["paths"]
    assert all(path.is_file() for path in paths)
    assert not list(tmp_path.rglob("*.partial"))


def test_methylation_values_are_copied_to_the_last_digit(tmp_path):
    """Long decimals: the text of the column is the same after the lift (pandas 3 reads a decimal back exactly)."""
    values = numpy.random.default_rng(7).random(4000)
    keys = [("22", 2 * i) for i in range(len(values))]
    table = pandas.DataFrame(
        {"chromosome": "22", "position": [p for _, p in keys], "samples_with_reads": 20, "min_reads": 5, "reads": 100, "methylation": values}
    )
    path = regions.methylation_cpg_sites(tmp_path, "ab")
    path.parent.mkdir(parents=True)
    table.to_csv(path, index=False)
    written = [line.rsplit(",", 1)[1] for line in path.read_text().splitlines()[1:]]

    mapping = {key: ("chr22", key[1], key[1] + 2, "+") for key in keys}
    genome = genome_of([("22", p) for _, p in keys], {"22": 2 * len(values)})
    kept = lift_over(tmp_path, samples=("ab",), lift=lift_from(mapping), genome=genome)["ab"]
    assert [line.rsplit(",", 1)[1] for line in kept.read_text().splitlines()[1:]] == written


def test_values_are_written_as_they_were_read(tmp_path):
    write_sites(tmp_path)
    before = {line.split(",")[1]: line.split(",", 2)[2] for line in regions.methylation_cpg_sites(tmp_path, "ab").read_text().splitlines()[1:]}
    after = lift_over(tmp_path)["ab"].read_text().splitlines()[1:]
    for line in after:
        fields = line.split(",")
        assert ",".join(fields[5:]) == before[fields[3]]


def test_summary_counts_what_became_of_every_site(tmp_path):
    write_sites(tmp_path)
    summary = pandas.read_csv(lift_over(tmp_path)["summary"], dtype={"chm13_chromosome": str}).set_index("chm13_chromosome")
    assert list(summary.index) == ["21", "22", "X", "all"]
    counts = {
        "listed": [3, 8, 2, 13],
        "lifted": [2, 7, 2, 11],
        "unmapped": [1, 1, 0, 2],
        "other_sequence": [0, 1, 0, 1],
        "not_adjacent": [0, 1, 0, 1],
        "not_cpg_in_grch38": [0, 1, 1, 2],
        "collision": [1, 1, 0, 2],
        "kept": [1, 3, 1, 5],
        "unmapped_deleted_in_new": [0, 1, 0, 1],
        "unmapped_partially_deleted_in_new": [1, 0, 0, 1],
        "kept_on_another_chromosome": [1, 0, 0, 1],
        "kept_on_minus_strand": [1, 1, 0, 2],
        "minus_strand_checked": [1, 1, 0, 2],
        "minus_strand_cg": [1, 1, 0, 2],
    }
    shares = {
        "cg_share": [1, 4 / 5, 1 / 2, 7 / 9],
        "cg_share_plus_strand": [1, 3 / 4, 1 / 2, 5 / 7],
        "cg_share_minus_strand": [1, 1, numpy.nan, 1],  # no site of X on the minus strand
    }
    assert set(summary.columns) == {*counts, *shares}
    for column, values in counts.items():
        assert summary[column].tolist() == values, column
    for column, values in shares.items():
        assert summary[column].to_numpy() == pytest.approx(values, nan_ok=True), column
    outcomes = ["unmapped", "other_sequence", "not_adjacent", "not_cpg_in_grch38", "collision", "kept"]
    assert (summary[outcomes].sum(axis=1) == summary["listed"]).all()


def test_unmapped_sites_are_kept_with_the_reason(tmp_path):
    write_sites(tmp_path)
    text = lift_over(tmp_path)["unmapped"].read_text()
    assert text == "#Deleted in new\nchr22\t30\t32\t2\t0\t+\n#Partially deleted in new\nchr21\t95\t97\t10\t0\t+\n"


def test_dropped_sites_are_kept_with_where_they_landed(tmp_path):
    sites = write_sites(tmp_path)
    dropped = pandas.read_csv(lift_over(tmp_path)["ab_dropped"], dtype={"chm13_chromosome": str})
    assert list(dropped.columns) == list(ml.DROPPED_COLUMNS)
    found = list(dropped[["chm13_chromosome", "chm13_position", "outcome", "sequence", "start", "end", "strand"]].itertuples(index=False, name=None))
    assert found == [  # in the order of the CHM13 table; the unmapped sites are in the other file
        ("22", 40, "other_sequence", "chr22_KI270731v1_random", 5, 7, "+"),
        ("22", 50, "not_adjacent", "chr22", 250, 253, "+"),
        ("22", 60, "not_cpg_in_grch38", "chr22", 300, 302, "+"),
        ("22", 70, "collision", "chr21", 400, 402, "+"),
        ("21", 5, "collision", "chr21", 400, 402, "+"),
        ("X", 99, "not_cpg_in_grch38", "chrX", 99, 101, "+"),
    ]
    assert dropped["min_reads"].tolist() == [3, 4, 5, 6, 8, 12]  # the row number of each in the CHM13 table
    assert dropped["methylation"].to_numpy() == pytest.approx(sites["methylation"].to_numpy()[[3, 4, 5, 6, 8, 12]])


def test_chromosomes_are_sorted_as_chromosomes_and_a_position_belongs_to_one(tmp_path):
    """2 before 10, X last; position 30 of four chromosomes is four places, not a collision."""
    mapping = {
        ("X", 3): ("chrX", 30, 32, "+"),
        ("10", 5): ("chr10", 30, 32, "+"),
        ("2", 5): ("chr2", 30, 32, "+"),
        ("1", 9): ("chr1", 30, 32, "+"),
        ("2", 1): ("chr2", 10, 12, "+"),
    }
    write_sites(tmp_path, keys=tuple(mapping))
    names = ("1", "2", "10", "X")
    genome = genome_of([(name, 30) for name in names] + [("2", 10)], dict.fromkeys(names, 100))
    files = lift_over(tmp_path, lift=lift_from(mapping), genome=genome)
    table = pandas.read_csv(files["ab"], **NAMES)
    assert places(table) == [("1", 30, "1", 9, "+"), ("2", 10, "2", 1, "+"), ("2", 30, "2", 5, "+"), ("10", 30, "10", 5, "+"), ("X", 30, "X", 3, "+")]
    summary = pandas.read_csv(files["summary"], dtype={"chm13_chromosome": str})
    assert summary["chm13_chromosome"].tolist() == ["1", "2", "10", "X", "all"]
    assert summary["collision"].sum() == 0
    assert pandas.read_csv(files["ab_dropped"]).empty


def test_a_site_is_dropped_when_another_lands_on_either_of_its_bases(tmp_path):
    mapping = {
        ("22", 10): ("chr22", 110, 112, "+"),
        ("22", 50): ("chr22", 110, 113, "+"),  # not adjacent, and its first base is the C of 22:10
        ("22", 20): ("chr22", 200, 202, "-"),
        ("22", 30): ("chr22", 199, 202, "+"),  # not adjacent, and its last base is the G of 22:20
        ("22", 90): ("chr22", 5, 7, "+"),
        ("22", 95): ("chr21", 5, 7, "+"),  # the same position as 22:90, on another chromosome
    }
    write_sites(tmp_path, keys=tuple(mapping))
    genome = genome_of([("22", 5), ("22", 110), ("22", 200), ("21", 5)], {"21": 500, "22": 500})
    files = lift_over(tmp_path, lift=lift_from(mapping), genome=genome)
    assert places(pandas.read_csv(files["ab"], **NAMES)) == [("21", 5, "22", 95, "+"), ("22", 5, "22", 90, "+")]
    dropped = pandas.read_csv(files["ab_dropped"]).set_index("chm13_position")["outcome"].to_dict()
    assert dropped == {10: "collision", 50: "not_adjacent", 20: "collision", 30: "not_adjacent"}


def test_tables_do_not_depend_on_how_many_rows_are_handled_at_a_time(tmp_path, monkeypatch):
    write_sites(tmp_path)
    whole = [path.read_text() for path in lift_over(tmp_path)["paths"]]
    monkeypatch.setattr(ml, "ROWS_AT_A_TIME", 3)
    assert [path.read_text() for path in lift_over(tmp_path)["paths"]] == whole
    trial = lift_over(tmp_path, chromosomes=["21", "X"], out_dir=tmp_path / "trial")["paths"]
    monkeypatch.setattr(ml, "ROWS_AT_A_TIME", 2_000_000)
    again = lift_over(tmp_path, chromosomes=["21", "X"], out_dir=tmp_path / "again")["paths"]
    assert [path.read_text() for path in trial] == [path.read_text() for path in again]


def test_shifted_positions_stop_the_run_and_write_nothing(tmp_path):
    write_sites(tmp_path)
    blank = numpy.frombuffer(b"A" * 500, dtype=numpy.uint8)
    with pytest.raises(ValueError, match="are CG in GRCh38"):
        lift_over(tmp_path, genome=lambda name: blank)
    with pytest.raises(ValueError, match="77.78% of the lifted sites are CG in GRCh38, under the 90% asked"):
        lift_over(tmp_path, min_cpg_share=ml.MIN_CPG_SHARE)
    assert not any(path.exists() for path in outputs(tmp_path))
    assert not (tmp_path / "tables").exists()
    assert not list(tmp_path.rglob("*.partial"))


def test_a_trial_on_some_chromosomes_writes_elsewhere(tmp_path):
    write_sites(tmp_path)
    with pytest.raises(ValueError, match="needs out_dir"):
        lift_over(tmp_path, chromosomes=["X"])
    with pytest.raises(ValueError, match="no CpG site"):
        lift_over(tmp_path, chromosomes=["7"], out_dir=tmp_path / "trial")
    files = lift_over(tmp_path, chromosomes=["21"], out_dir=tmp_path / "trial")
    assert [path.name for path in files["paths"]] == [path.name for path in outputs(tmp_path)]
    assert {path.parent for path in files["paths"]} == {tmp_path / "trial"}
    assert not any(path.exists() for path in outputs(tmp_path))
    # 21:5 is alone on its position once 22:70 is not lifted with it
    for samples in GROUPS:
        assert places(pandas.read_csv(files[samples], **NAMES)) == [("1", 50, "21", 80, "-"), ("21", 400, "21", 5, "+")]


def test_a_lift_that_loses_or_repeats_a_site_is_refused(tmp_path):
    write_sites(tmp_path)

    def losing(bed, lifted, unmapped):
        made_up_lift(bed, lifted, unmapped)
        Path(lifted).write_text("".join(Path(lifted).read_text().splitlines(keepends=True)[1:]))

    def repeating(bed, lifted, unmapped):
        made_up_lift(bed, lifted, unmapped)
        lines = Path(lifted).read_text().splitlines(keepends=True)
        Path(lifted).write_text("".join([*lines, lines[0]]))

    with pytest.raises(ValueError, match="for 13 sites"):
        lift_over(tmp_path, lift=losing)
    with pytest.raises(ValueError, match="more than one place"):
        lift_over(tmp_path, lift=repeating)
    assert not any(path.exists() for path in outputs(tmp_path))


def test_missing_program_or_chain_is_reported(tmp_path):
    write_sites(tmp_path)
    with pytest.raises(FileNotFoundError, match="liftOver is missing"):
        ml.run(tmp_path, tmp_path / "tables", genome=made_up_genome(), report=lambda message: None)
    program = regions.methylation_liftover_program(tmp_path)
    program.parent.mkdir(parents=True)
    program.write_text("")
    with pytest.raises(FileNotFoundError, match="chm13v2-grch38.chain is missing"):
        ml.run(tmp_path, tmp_path / "tables", genome=made_up_genome(), report=lambda message: None)


def test_grch38_sequence_is_upper_case(tmp_path, monkeypatch):
    h5seqs = pytest.importorskip("cogent3_h5seqs")
    eti_genome = pytest.importorskip("ensembl_tui._genome")
    from estimating_ud import triplet_coords

    class Store:
        def get_seq_bytes(self, seqid):
            return {"22": b"NacgCGn"}[seqid]

    class Config:
        def installed_genome(self, species):
            return tmp_path / species

    calls = []
    monkeypatch.setattr(triplet_coords, "open_install", lambda install: (calls.append(install), "homo_sapiens", Config()))
    monkeypatch.setattr(h5seqs, "load_seqs_data_unaligned", lambda path, mode="unset", **kwargs: (calls.append((path, mode)), Store())[1])
    sequence = ml.open_grch38(tmp_path)(22)
    assert bytes(sequence) == b"NACGCGN"
    assert ml.is_cpg(sequence, [1, 2, 4]).tolist() == [False, True, True]
    assert calls == [tmp_path / "install", (tmp_path / "homo_sapiens" / eti_genome.SEQ_STORE_NAME, "r")]


def test_cli_writes_every_file(tmp_path, monkeypatch):
    write_sites(tmp_path, keys=[key for key in LIFT if key not in {("22", 60), ("X", 99)}])  # every checked site is CG
    for needed in (regions.methylation_liftover_program(tmp_path), regions.methylation_chain(tmp_path)):
        needed.parent.mkdir(parents=True, exist_ok=True)
        needed.write_text("")
    given = []

    def lift(program, chain, bed, lifted, unmapped):
        given.append((program, chain))
        made_up_lift(bed, lifted, unmapped)

    monkeypatch.setattr(ml, "run_liftover", lift)
    monkeypatch.setattr(ml, "open_grch38", lambda data_root: made_up_genome())
    result = CliRunner().invoke(main, ["methylation-liftover", "--data-root", str(tmp_path), "--results-dir", str(tmp_path / "results")])
    assert result.exit_code == 0, result.output
    assert given == [(regions.methylation_liftover_program(tmp_path), regions.methylation_chain(tmp_path))]
    for samples in GROUPS:
        assert f"{samples}: 5 sites kept on GRCh38, 4 mapped and dropped" in result.output
        assert len(pandas.read_csv(regions.methylation_cpg_sites_grch38(tmp_path, samples))) == 5
        assert len(pandas.read_csv(regions.methylation_liftover_dropped(tmp_path, samples))) == 4
    assert (tmp_path / "results" / "tables" / "deSenaMethylation" / "methylation_liftover_summary.csv").is_file()
    assert regions.methylation_liftover_unmapped(tmp_path).is_file()


def real_liftover():
    root = os.environ.get("DATA_HUMCHIMPORANGOR114")
    program = regions.methylation_liftover_program(root) if root else None
    return program if program is not None and os.access(program, os.X_OK) else None


@pytest.mark.skipif(real_liftover() is None, reason="needs the liftOver program of the data store")
def test_the_real_liftover_on_a_made_up_chain(tmp_path):
    """One chain on the plus strand, one inverted; the lower coordinate of an inverted pair is its C on GRCh38."""
    chain = tmp_path / "made_up.chain"
    chain.write_text(
        "chain 1000 chr22 1000 + 0 100 chr22 2000 + 500 600 1\n100\n\n"
        "chain 1000 chr22 1000 + 200 300 chr22 2000 - 1000 1100 2\n100\n\n"
    )
    sites = pandas.DataFrame({"chromosome": ["22", "22", "22", "22"], "position": [10, 210, 99, 150]})
    bed, lifted, unmapped = (tmp_path / name for name in ("sites.bed", "lifted.bed", "unmapped.bed"))
    ml.write_bed(sites, bed)
    ml.run_liftover(real_liftover(), chain, bed, lifted, unmapped)
    found = ml.read_lifted(lifted)
    # 210-212 on the old plus strand is 1010-1012 on the new minus strand: 2000 - 1012 = 988 on the plus strand
    assert found[["chrom", "start", "end", "name", "strand"]].to_numpy().tolist() == [["chr22", 510, 512, 0, "+"], ["chr22", 988, 990, 1, "-"]]
    not_mapped = ml.read_unmapped(unmapped)
    assert not_mapped["name"].tolist() == [2, 3]  # 99-101 is cut by the end of the chain, 150 is in no chain
    assert all(not_mapped["reason"].str.contains("eleted in new"))

    with pytest.raises(RuntimeError, match="liftOver stopped"):
        ml.run_liftover(real_liftover(), tmp_path / "no_such.chain", bed, lifted, unmapped)
