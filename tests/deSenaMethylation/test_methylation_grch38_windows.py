"""Tests of ``ud methylation-grch38-windows`` on a made-up table of CpGs and its pooled reads (no real data)."""

import pandas
import pytest
from click.testing import CliRunner

from estimating_ud import regions
from estimating_ud.cli import main
from estimating_ud.deSenaMethylation import methylation_grch38_windows as mgw

NAMES = {"dtype": {"chromosome": str}}  # without it pandas reads 1-22 as numbers
HEADER = "chromosome,position,region,region_g,in_methylation_table,samples_with_reads,min_reads,reads,methylation"
ROWS = [
    "2,5,cds,cds,1,10,2,40,0.25",
    "2,999,cds,introns,1,10,1,30,0.75",  # the last position of the window from 0
    "2,1000,introns,introns,1,3,0,9,1.0",  # the first of the window from 1000
    "2,1500,introns,introns,0,,,,",  # not in the methylation table
    "2,1700,introns,introns,1,0,0,0,",  # listed without reads
    "2,5200,other,other,0,,,,",  # a window where no CpG has a value
    "10,10,utr5,utr5,1,10,5,90,0.1",  # chromosome 10 comes after 2
    "10,20,utr5,utr5,1,10,5,90,0.2",
    "10,30,utr5,utr5,1,10,5,90,0.6",
    "X,2999,other,other,1,10,5,50,0.5",
]
# methylated reads of the CpGs that are in the methylation table, in their order, added over the samples
METHYLATED = [10, 30, 9, 0, 9, 18, 54, 25]


def write_cpgs(data_root, rows=ROWS, samples="a"):
    path = regions.methylation_cpg_regions(data_root, samples)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join([HEADER, *rows]) + "\n")
    return path


def write_pooled(data_root, rows=ROWS, methylated=METHYLATED, samples="a", path=None):
    """The table of pooled reads of the CpGs of ``rows`` that are in the methylation table, with their reads."""
    listed = [line.split(",") for line in rows if line.split(",")[4] == "1"]
    lines = ["chromosome,position,methylated_reads,reads"]
    lines += [f"{fields[0]},{fields[1]},{count},{fields[7]}" for fields, count in zip(listed, methylated, strict=True)]
    path = path or regions.methylation_pooled_reads(data_root, samples)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n")
    return path


def quiet(line):
    pass


@pytest.fixture
def data_root(tmp_path):
    write_cpgs(tmp_path)
    write_pooled(tmp_path)
    return tmp_path


def test_path(tmp_path):
    folder = tmp_path / "methylation_coordinates"
    assert regions.methylation_grch38_windows(tmp_path, "a", 1000) == folder / "CpGs_GRCh38_methylation_a_window1000.csv"
    assert regions.methylation_grch38_windows(tmp_path, "ab", 100) == folder / "CpGs_GRCh38_methylation_ab_window100.csv"
    with pytest.raises(ValueError, match="samples must be one of"):
        regions.methylation_grch38_windows(tmp_path, "both", 1000)


def test_a_window_has_the_mean_of_its_cpgs_and_its_methylated_reads_over_its_reads(data_root):
    path = mgw.run(data_root, report=quiet)
    assert path == regions.methylation_grch38_windows(data_root, "a", 1000)
    assert path.read_text().splitlines() == [
        "chromosome,start,stop,cpgs,cpgs_with_value,methylation_mean_of_cpgs,reads,methylated_reads,methylation_pooled_reads",
        "2,0,1000,2,2,0.5,70,40,0.5714285714285714",  # (0.25 + 0.75) / 2, and (10 + 30) / (40 + 30)
        "2,1000,2000,3,1,1.0,9,9,1.0",  # the two CpGs without a value are counted and enter neither value
        "2,5000,6000,1,0,,0,0,",  # no CpG with a value and no read: empty, not 0
        "10,0,1000,3,3,0.3,270,81,0.3",
        "X,2000,3000,1,1,0.5,50,25,0.5",
    ]


def test_the_mean_is_over_the_cpgs_and_the_pooled_value_over_the_reads():
    sites = pandas.DataFrame(
        {"chromosome": ["1", "1"], "position": [1, 2], "methylation": [0.0, 1.0], "methylated_reads": [0, 999], "reads": [1, 999]}
    )
    table = mgw.window_table(sites)
    assert table["methylation_mean_of_cpgs"].tolist() == [0.5]
    assert table["methylation_pooled_reads"].tolist() == [0.999]


def test_windows_of_another_size(data_root):
    table = pandas.read_csv(mgw.run(data_root, window=500, report=quiet), **NAMES)
    assert table.columns.tolist() == list(mgw.COLUMNS)
    assert list(zip(table["chromosome"], table["start"], table["stop"], table["cpgs"], table["reads"], table["methylated_reads"])) == [
        ("2", 0, 500, 1, 40, 10), ("2", 500, 1000, 1, 30, 30), ("2", 1000, 1500, 1, 9, 9), ("2", 1500, 2000, 2, 0, 0),
        ("2", 5000, 5500, 1, 0, 0), ("10", 0, 500, 3, 270, 81), ("X", 2500, 3000, 1, 50, 25),
    ]
    assert regions.methylation_grch38_windows(data_root, "a", 500).is_file()
    whole = pandas.read_csv(mgw.run(data_root, window=10_000, report=quiet), **NAMES)
    assert whole["cpgs"].tolist() == [6, 3, 1] and whole["cpgs_with_value"].tolist() == [3, 3, 1]
    assert whole["methylation_mean_of_cpgs"].tolist() == pytest.approx([2 / 3, 0.3, 0.5])
    assert whole["methylation_pooled_reads"].tolist() == pytest.approx([49 / 79, 0.3, 0.5])


def test_every_cpg_and_every_read_is_in_one_window(data_root):
    lines = []
    table = pandas.read_csv(mgw.run(data_root, report=lines.append), **NAMES)
    assert table["cpgs"].sum() == len(ROWS) and table["cpgs_with_value"].sum() == 7
    assert table["reads"].sum() == 399 and table["methylated_reads"].sum() == sum(METHYLATED)
    assert (table["stop"] - table["start"] == 1000).all() and (table["start"] % 1000 == 0).all()
    assert lines == [
        "10 CpGs, 7 with a value, in 5 windows of 1000 bases; 4 windows have a mean of CpGs, 4 have reads (155 methylated reads of 399)"
    ]


def test_pooled_reads_of_other_cpgs_or_other_samples_are_refused(data_root):
    write_pooled(data_root, rows=ROWS[:-1], methylated=METHYLATED[:-1])  # a CpG fewer
    with pytest.raises(ValueError, match="does not list the 8 CpGs"):
        mgw.run(data_root, report=quiet)
    moved = [line.replace("2,999,", "2,998,") for line in ROWS]
    write_pooled(data_root, rows=moved)
    with pytest.raises(ValueError, match="does not list the 8 CpGs"):
        mgw.run(data_root, report=quiet)
    swapped = [ROWS[1], ROWS[0], *ROWS[2:]]
    write_pooled(data_root, rows=swapped, methylated=[30, 10, *METHYLATED[2:]])  # not in the order of the table of CpGs
    with pytest.raises(ValueError, match="does not list the 8 CpGs"):
        mgw.run(data_root, report=quiet)
    other = [line.replace(",40,0.25", ",41,0.25") for line in ROWS]  # one read more at a CpG: other samples
    write_pooled(data_root, rows=other)
    with pytest.raises(ValueError, match="not of the same samples"):
        mgw.run(data_root, report=quiet)
    write_pooled(data_root, methylated=[41, *METHYLATED[1:]])  # more methylated reads than reads
    with pytest.raises(ValueError, match="more methylated reads than reads"):
        mgw.run(data_root, report=quiet)
    assert not list(data_root.rglob("*window*"))


def test_refusals(tmp_path):
    with pytest.raises(FileNotFoundError, match="CpGs_GRCh38_regions_methylation_a.csv is missing"):
        mgw.run(tmp_path, report=quiet)
    write_cpgs(tmp_path)
    with pytest.raises(FileNotFoundError, match="methylation_CpGsites_a_GRCh38_pooledreads.csv is missing .ud methylation-pooled-reads"):
        mgw.run(tmp_path, report=quiet)
    write_pooled(tmp_path)
    for window in (0, -5, 2.5, True):
        with pytest.raises(ValueError, match="number of bases"):
            mgw.run(tmp_path, window=window, report=quiet)
    rows = [*ROWS, "MT,5,other,other,0,,,,"]
    write_cpgs(tmp_path, rows)
    with pytest.raises(ValueError, match="on MT"):
        mgw.run(tmp_path, report=quiet)
    path = write_cpgs(tmp_path)
    path.write_text(path.read_text().replace("methylation\n", "level\n", 1))
    with pytest.raises(ValueError, match="has no column methylation"):
        mgw.run(tmp_path, report=quiet)
    write_cpgs(tmp_path, [])
    with pytest.raises(ValueError, match="lists no CpG"):
        mgw.run(tmp_path, report=quiet)
    assert not list(tmp_path.rglob("*window*"))


def test_a_trial_writes_elsewhere(data_root):
    path = mgw.run(data_root, report=quiet, out_dir=data_root / "trial")
    assert path == data_root / "trial" / "CpGs_GRCh38_methylation_a_window1000.csv" and path.is_file()
    assert not regions.methylation_grch38_windows(data_root, "a", 1000).exists()
    with pytest.raises(ValueError, match="needs out_dir"):
        mgw.run(data_root, chromosomes=["10"], report=quiet)
    # one chromosome, with a table of pooled reads that holds only that chromosome
    elsewhere = write_pooled(data_root, rows=ROWS[6:9], methylated=METHYLATED[4:7], path=data_root / "trial" / "pooled.csv")
    path = mgw.run(data_root, chromosomes=["10"], pooled=elsewhere, report=quiet, out_dir=data_root / "trial10")
    assert path.read_text().splitlines()[1:] == ["10,0,1000,3,3,0.3,270,81,0.3"]
    # the table of every chromosome serves a trial on one too
    path = mgw.run(data_root, chromosomes=["X"], report=quiet, out_dir=data_root / "trialX")
    assert path.read_text().splitlines()[1:] == ["X,2000,3000,1,1,0.5,50,25,0.5"]


def test_other_samples_have_their_tables(data_root):
    write_cpgs(data_root, ROWS[:2], samples="b")
    write_pooled(data_root, ROWS[:2], METHYLATED[:2], samples="b")
    assert mgw.run(data_root, samples="b", report=quiet).name == "CpGs_GRCh38_methylation_b_window1000.csv"


def test_cli(data_root):
    runner = CliRunner()
    result = runner.invoke(main, ["methylation-grch38-windows", "--data-root", str(data_root)])
    assert result.exit_code == 0, result.output
    assert "in 5 windows of 1000 bases" in result.output
    assert len(pandas.read_csv(regions.methylation_grch38_windows(data_root, "a", 1000))) == 5
    result = runner.invoke(
        main,
        ["methylation-grch38-windows", "--data-root", str(data_root), "--window", "500", "--chrm", "2", "--out-dir", str(data_root / "t"),
         "--pooled-reads", str(regions.methylation_pooled_reads(data_root, "a"))],
    )
    assert result.exit_code == 0, result.output
    assert len(pandas.read_csv(data_root / "t" / "CpGs_GRCh38_methylation_a_window500.csv")) == 5
    assert runner.invoke(main, ["methylation-grch38-windows", "--data-root", str(data_root), "--window", "0"]).exit_code == 2
