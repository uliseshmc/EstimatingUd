"""Tests of ``ud methylation-level-windows`` on a made-up window table (no real data)."""

import numpy
import pandas
import pytest
from click.testing import CliRunner

from estimating_ud import regions
from estimating_ud.cli import main
from estimating_ud.deSenaMethylation import methylation_level_windows as mlw

HEADER = "chromosome,start,stop,cpgs,cpgs_with_value,methylation_mean_of_cpgs,reads,methylated_reads,methylation_pooled_reads"
# chromosome, start, methylated reads, reads (0 reads: no value); every window is of 1000 bases
WINDOWS = [
    ("1", 0, 1, 10),  # low: three consecutive windows are one stretch
    ("1", 1000, 0, 10),
    ("1", 2000, 4, 10),
    ("1", 3000, 9, 10),  # high
    ("1", 4000, 5, 10),  # exactly 0.5: in neither, and it ends the high stretch
    ("1", 5000, 8, 10),  # high
    ("1", 6000, 7, 10),
    ("1", 7000, 0, 0),  # no value: ends the stretch
    ("1", 8000, 6, 10),  # high
    ("1", 10000, 6, 10),  # high, but window 9000 is not in the table: a new stretch
    ("1", 11000, 2, 10),  # low
    ("2", 0, 3, 10),  # low on another chromosome: not joined to a stretch of chromosome 1
    ("2", 1000, 3, 10),
    ("10", 5000, 10, 10),  # high
    ("X", 5000, 10, 10),  # high at the same start on another chromosome: not joined
    ("X", 6000, 10, 10),
]
LOW = [("1", 0, 3000), ("1", 11000, 12000), ("2", 0, 2000)]
HIGH = [("1", 3000, 4000), ("1", 5000, 7000), ("1", 8000, 9000), ("1", 10000, 11000), ("10", 5000, 6000), ("X", 5000, 7000)]


def line(chromosome, start, methylated, reads, window=1000):
    value = "" if reads == 0 else repr(methylated / reads)
    return f"{chromosome},{start},{start + window},3,{3 if reads else 0},{value},{reads},{methylated},{value}"


def write_windows(data_root, windows=WINDOWS, samples="a", window=1000, header=HEADER):
    path = regions.methylation_grch38_windows(data_root, samples, window)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join([header, *(line(*row, window=window) for row in windows)]) + "\n")
    return path


def read(path):
    return pandas.read_csv(path, comment="#", dtype={"chromosome": str})


def rows(table):
    return [(c, int(a), int(b)) for c, a, b in table[["chromosome", "start", "stop"]].itertuples(index=False)]


def quiet(line):
    pass


@pytest.fixture
def data_root(tmp_path):
    write_windows(tmp_path)
    return tmp_path


def test_paths(tmp_path):
    folder = tmp_path / "methylation_coordinates"
    assert regions.methylation_level_windows(tmp_path, "low", "a") == folder / "CpGs_lowmethylation_a_windows.csv"
    assert regions.methylation_level_windows(tmp_path, "high", "a") == folder / "CpGs_highmethylation_a_windows.csv"
    assert regions.methylation_level_windows(tmp_path, "high", "ab") == folder / "CpGs_highmethylation_ab_windows.csv"
    # another window size or threshold is in the name, so it never replaces the tables of 1 kb and 0.5
    assert regions.methylation_level_windows(tmp_path, "low", "a", 1000, 0.2).name == "CpGs_lowmethylation_a_windows_window1000_threshold0.2.csv"
    assert regions.methylation_level_windows(tmp_path, "low", "a", 500, 0.5).name == "CpGs_lowmethylation_a_windows_window500_threshold0.5.csv"
    with pytest.raises(ValueError, match="low or high"):
        regions.methylation_level_windows(tmp_path, "middle", "a")
    with pytest.raises(ValueError, match="samples must be one of"):
        regions.methylation_level_windows(tmp_path, "low", "c")


def test_consecutive_windows_of_a_level_are_one_row(data_root):
    paths = mlw.run(data_root, report=quiet)
    assert paths == {level: regions.methylation_level_windows(data_root, level, "a") for level in ("low", "high")}
    low, high = read(paths["low"]), read(paths["high"])
    assert list(low.columns) == list(high.columns) == ["chromosome", "start", "stop"]
    assert rows(low) == LOW
    assert rows(high) == HIGH


def test_a_window_at_the_threshold_without_a_value_or_absent_is_in_neither_table(data_root):
    paths = mlw.run(data_root, report=quiet)
    covered = {(c, s) for path in paths.values() for c, a, b in rows(read(path)) for s in range(a, b, 1000)}
    assert ("1", 4000) not in covered  # exactly 0.5
    assert ("1", 7000) not in covered  # no read
    assert ("1", 9000) not in covered  # not in the window table
    assert covered == {(c, s) for c, s, m, r in WINDOWS if r and m / r != 0.5}


def test_no_window_is_in_both_tables_and_every_stretch_is_whole_windows(data_root):
    paths = mlw.run(data_root, report=quiet)
    low = {(c, s) for c, a, b in rows(read(paths["low"])) for s in range(a, b, 1000)}
    high = {(c, s) for c, a, b in rows(read(paths["high"])) for s in range(a, b, 1000)}
    assert not low & high
    assert low == {(c, s) for c, s, m, r in WINDOWS if r and m / r < 0.5}
    assert high == {(c, s) for c, s, m, r in WINDOWS if r and m / r > 0.5}
    for path in paths.values():
        table = read(path)
        assert ((table["stop"] - table["start"]) % 1000 == 0).all()
        assert (table["stop"] > table["start"]).all()


def test_the_first_lines_say_the_threshold_the_source_and_that_windows_were_joined(data_root):
    paths = mlw.run(data_root, report=quiet, written="2026-12-16")
    for level, words, sign, count in (("low", "lower than", "<", "6 windows in 3 rows"), ("high", "higher than", ">", "8 windows in 6 rows")):
        text = paths[level].read_text().splitlines()
        notes = [row for row in text if row.startswith("#")]
        assert text[: len(notes)] == notes  # the notes come first, then the header and the rows
        assert text[len(notes)] == "chromosome,start,stop"
        assert not any(row.startswith("#") for row in text[len(notes) :])
        joined = "\n".join(notes)
        assert f"methylation_pooled_reads is {words} 0.5" in joined
        assert f"# level: {level} (methylation_pooled_reads {sign} 0.5)" in notes
        assert "# threshold: 0.5; a window whose value is exactly 0.5 is in neither table" in notes
        assert "# source_file: CpGs_GRCh38_methylation_a_window1000.csv (written by ud methylation-grch38-windows)" in notes
        assert any(row.startswith("# source_column: methylation_pooled_reads") for row in notes)
        assert any(row.startswith("# window: 1000 bases; a row is one or more windows of the source file joined") for row in notes)
        assert "# samples: a (the 10 sperm samples of time point a of GSE222340)" in notes
        assert f"# windows_joined: {count}" in notes
        assert "# written: 2026-12-16 by ud methylation-level-windows" in notes


def test_another_threshold_and_another_window_size(tmp_path):
    write_windows(tmp_path)
    paths = mlw.run(tmp_path, threshold=0.3, report=quiet)
    assert paths["low"].name == "CpGs_lowmethylation_a_windows_window1000_threshold0.3.csv"
    # 0.3 itself (chromosome 2) is in neither table now, and 0.4 and 0.5 are high
    assert rows(read(paths["low"])) == [("1", 0, 2000), ("1", 11000, 12000)]
    assert rows(read(paths["high"])) == [("1", 2000, 7000), ("1", 8000, 9000), ("1", 10000, 11000), ("10", 5000, 6000), ("X", 5000, 7000)]
    assert "# threshold: 0.3; a window whose value is exactly 0.3 is in neither table" in paths["low"].read_text()
    assert not regions.methylation_level_windows(tmp_path, "low", "a").exists()

    write_windows(tmp_path, [("3", 0, 1, 10), ("3", 500, 1, 10), ("3", 1500, 9, 10), ("3", 2000, 9, 10)], window=500)
    paths = mlw.run(tmp_path, window=500, report=quiet)
    assert paths["high"].name == "CpGs_highmethylation_a_windows_window500_threshold0.5.csv"
    assert rows(read(paths["low"])) == [("3", 0, 1000)]
    assert rows(read(paths["high"])) == [("3", 1500, 2500)]
    assert "# window: 500 bases" in paths["high"].read_text()


def test_a_level_with_no_window_gives_a_table_with_no_row(tmp_path):
    write_windows(tmp_path, [("4", 0, 9, 10), ("4", 1000, 9, 10)])
    paths = mlw.run(tmp_path, report=quiet)
    assert rows(read(paths["high"])) == [("4", 0, 2000)]
    low = read(paths["low"])
    assert list(low.columns) == ["chromosome", "start", "stop"]
    assert low.empty
    assert "# windows_joined: 0 windows in 0 rows" in paths["low"].read_text()


def test_joined_and_its_check():
    windows = pandas.DataFrame(
        {
            "chromosome": ["1", "1", "1", "2"],
            "start": [0, 1000, 3000, 4000],
            "stop": [1000, 2000, 4000, 5000],
            "methylation_pooled_reads": [0.1, 0.2, 0.3, 0.4],
        }
    )
    chosen = numpy.array([True, True, True, True])
    stretches = mlw.joined(windows, chosen)
    assert rows(stretches) == [("1", 0, 2000), ("1", 3000, 4000), ("2", 4000, 5000)]
    mlw.check_stretches(stretches, windows, chosen, 1000)
    with pytest.raises(RuntimeError, match="every window of the level once"):
        mlw.check_stretches(stretches.iloc[:2], windows, chosen, 1000)
    touching = pandas.DataFrame({"chromosome": ["1", "1", "1", "2"], "start": [0, 1000, 3000, 4000], "stop": [1000, 2000, 4000, 5000]})
    with pytest.raises(RuntimeError, match="touch"):
        mlw.check_stretches(touching, windows, chosen, 1000)
    moved = pandas.DataFrame({"chromosome": ["1", "1", "2"], "start": [0, 4000, 4000], "stop": [2000, 5000, 5000]})
    with pytest.raises(RuntimeError, match="not made of the windows"):
        mlw.check_stretches(moved, windows, chosen, 1000)
    assert mlw.joined(windows, numpy.zeros(4, dtype=bool)).empty
    with pytest.raises(ValueError, match="one of low, high"):
        mlw.of_level(windows, "middle")


def test_refusals(tmp_path):
    with pytest.raises(FileNotFoundError, match="ud methylation-grch38-windows writes it"):
        mlw.run(tmp_path, report=quiet)
    for bad in (-0.1, 1.5, "0.5", True):
        with pytest.raises(ValueError, match="the threshold is a methylation level"):
            mlw.run(tmp_path, threshold=bad, report=quiet)

    write_windows(tmp_path, header=HEADER.replace("methylation_pooled_reads", "methylation"))
    with pytest.raises(ValueError, match="has no column methylation_pooled_reads"):
        mlw.run(tmp_path, report=quiet)
    write_windows(tmp_path, [])
    with pytest.raises(ValueError, match="lists no window"):
        mlw.run(tmp_path, report=quiet)
    write_windows(tmp_path, [("1", 0, 1, 10), ("MT", 0, 1, 10)])
    with pytest.raises(ValueError, match="not among chromosomes 1-22, X and Y"):
        mlw.run(tmp_path, report=quiet)
    # the table of windows of 500 bases under the name of the table of 1000, and a start that is no multiple
    path = write_windows(tmp_path, [("1", 0, 1, 10)], window=500)
    path.rename(regions.methylation_grch38_windows(tmp_path, "a", 1000))
    with pytest.raises(ValueError, match="not a table of windows of 1000 bases"):
        mlw.run(tmp_path, report=quiet)
    write_windows(tmp_path, [("1", 250, 1, 10)])
    with pytest.raises(ValueError, match="not a table of windows of 1000 bases"):
        mlw.run(tmp_path, report=quiet)
    for unsorted in (
        [("1", 1000, 1, 10), ("1", 0, 1, 10)],  # starts out of order
        [("2", 0, 1, 10), ("1", 0, 1, 10)],  # chromosomes out of order
        [("10", 0, 1, 10), ("2", 0, 1, 10)],  # sorted as text, not as chromosomes
        [("1", 0, 1, 10), ("1", 0, 1, 10)],  # a window listed twice
    ):
        write_windows(tmp_path, unsorted)
        with pytest.raises(ValueError, match="not sorted by chromosome"):
            mlw.run(tmp_path, report=quiet)
    write_windows(tmp_path, [("1", 0, 11, 10)])
    with pytest.raises(ValueError, match="outside 0 to 1"):
        mlw.run(tmp_path, report=quiet)
    # nothing was written by a run that was refused
    assert not list(regions.methylation_dir(tmp_path).glob("CpGs_*methylation_a_windows*"))


def test_a_trial_writes_elsewhere_and_other_samples_have_their_tables(data_root):
    paths = mlw.run(data_root, out_dir=data_root / "trial", report=quiet)
    assert paths["low"] == data_root / "trial" / "CpGs_lowmethylation_a_windows.csv"
    assert not regions.methylation_level_windows(data_root, "low", "a").exists()
    with pytest.raises(FileNotFoundError, match="CpGs_GRCh38_methylation_b_window1000.csv is missing"):
        mlw.run(data_root, samples="b", report=quiet)
    write_windows(data_root, [("5", 0, 1, 10)], samples="b")
    paths = mlw.run(data_root, samples="b", report=quiet)
    assert paths["low"].name == "CpGs_lowmethylation_b_windows.csv"
    assert "# source_file: CpGs_GRCh38_methylation_b_window1000.csv" in paths["low"].read_text()


def test_cli(data_root):
    runner = CliRunner()
    result = runner.invoke(main, ["methylation-level-windows", "--data-root", str(data_root)])
    assert result.exit_code == 0, result.output
    assert "16 windows of 1000 bases" in result.output
    assert "6 lower than 0.5 in 3 stretches, 8 higher than 0.5 in 6 stretches; 1 at 0.5 and 1 without a value are in neither" in result.output
    assert rows(read(regions.methylation_level_windows(data_root, "low", "a"))) == LOW
    result = runner.invoke(main, ["methylation-level-windows", "--data-root", str(data_root), "--threshold", "0.3", "--out-dir", str(data_root / "t")])
    assert result.exit_code == 0, result.output
    assert (data_root / "t" / "CpGs_highmethylation_a_windows_window1000_threshold0.3.csv").is_file()
    assert runner.invoke(main, ["methylation-level-windows", "--data-root", str(data_root), "--threshold", "2"]).exit_code == 2
