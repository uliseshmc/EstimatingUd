"""Tests of ``ud methylation-pooled-reads`` on a made-up archive and a made-up table of lifted sites (no real data)."""

import pytest
from click.testing import CliRunner

from estimating_ud import regions
from estimating_ud.cli import main
from estimating_ud.deSenaMethylation import methylation_pooled_reads as mpr
from tests.deSenaMethylation.test_methylation_windows import row, write_archive

# the sites the lift kept: GRCh38 chromosome and position, T2T-CHM13 chromosome and position, strand
SITES = [("21", 500, "21", 10, "+"), ("22", 40, "22", 50, "-"), ("22", 110, "22", 10, "+"), ("X", 7, "X", 7, "+")]
# reads of each site added over the samples of a group, as the table of the sites has them
READS = {"a": [0, 12, 22, 3], "b": [0, 0, 20, 100], "ab": [0, 12, 42, 103]}
POOLED = {
    "a": ["21,500,0,0", "22,40,7,12", "22,110,12,22", "X,7,2,3"],
    "b": ["21,500,0,0", "22,40,0,0", "22,110,10,20", "X,7,100,100"],
    "ab": ["21,500,0,0", "22,40,7,12", "22,110,22,42", "X,7,102,103"],
}
HEADER = "chromosome,position,methylated_reads,reads"


def made_up_samples():
    """sample name -> lines. Every sample has 1 methylated read of 2 at chr22:10, which is 22:110 on GRCh38."""
    samples = {f"D{donor}{time}": [row("chr22", 10, 1, 2)] for donor in range(1, 11) for time in "ab"}
    samples["D1a"] = [
        row("chrM", 10, 5, 5, strand="-"),  # another sequence: not read, whatever its row holds
        row("chr22_KI270731v1_random", 10, 5, 5),
        row("chr22", 99, 9, 9),  # a site the lift did not keep
        row("chr22", 50, 0, 5),  # after chr22:10 in the files, before it on GRCh38 (22:40)
        row("chr22", 10, 3, 4),
    ]
    samples["D2a"] = [row("chr22", 10, 1, 2), row("chr22", 50, 7, 7)]
    samples["D3a"] = [row("chr21", 10, 0, 0), row("chr22", 10, 1, 2)]  # listed without reads
    samples["D10a"] = [row("chr22", 10, 1, 2), row("chrX", 7, 2, 3)]
    samples["D1b"] = [row("chr22", 10, 1, 2), row("chrX", 7, 100, 100)]  # a sample of the other time point
    return samples


def write_sites(data_root, samples="a", reads=None, sites=SITES):
    path = regions.methylation_cpg_sites_grch38(data_root, samples)
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = ["chromosome,position,chm13_chromosome,chm13_position,strand,samples_with_reads,min_reads,reads,methylation"]
    for (chrm, position, chm13_chrm, chm13_position, strand), n in zip(sites, reads or READS[samples]):
        lines.append(f"{chrm},{position},{chm13_chrm},{chm13_position},{strand},{int(n > 0)},0,{n},{'0.5' if n else ''}")
    path.write_text("\n".join(lines) + "\n")
    return path


def quiet(line):
    pass


@pytest.fixture
def data_root(tmp_path):
    write_archive(tmp_path, made_up_samples())
    for samples in READS:
        write_sites(tmp_path, samples)
    return tmp_path


def test_path(tmp_path):
    folder = tmp_path / "methylation_coordinates" / "intermediate_files"
    assert regions.methylation_pooled_reads(tmp_path, "a") == folder / "methylation_CpGsites_a_GRCh38_pooledreads.csv"
    with pytest.raises(ValueError, match="samples must be one of"):
        regions.methylation_pooled_reads(tmp_path, "both")


@pytest.mark.parametrize("samples", ["a", "b", "ab"])
def test_reads_of_the_samples_of_the_group_are_added_at_each_site(data_root, samples):
    path = mpr.run(data_root, samples=samples, report=quiet)
    assert path == regions.methylation_pooled_reads(data_root, samples)
    assert path.read_text().splitlines() == [HEADER, *POOLED[samples]]


def test_report_names_every_sample_and_the_totals(data_root):
    lines = []
    mpr.run(data_root, report=lines.append)
    assert lines[0] == "4 sites in methylation_CpGsites_a_GRCh38.csv"
    assert lines[1] == "D1a: 3 CpGs listed on the chromosomes of the sites, 2 of them sites of the table"
    assert len(lines) == 12 and all(line.startswith(f"D{donor}a: ") for donor, line in enumerate(lines[1:11], start=1))
    assert lines[-1].startswith("10 samples, 4 sites, 3 with reads: 21 methylated reads of 37 (0.5676)")


def test_reads_that_are_not_those_of_the_table_stop_the_run(data_root):
    write_sites(data_root, "a", reads=[0, 12, 20, 3])  # 22 reads at 22:110, not 20
    with pytest.raises(ValueError, match="do not add up .* at 1 of 4 sites .* chromosome 22, position 110, 22 against 20"):
        mpr.run(data_root, report=quiet)
    write_sites(data_root, "a", reads=READS["b"])  # the reads of the other time point
    with pytest.raises(ValueError, match="do not add up"):
        mpr.run(data_root, report=quiet)
    assert not regions.methylation_pooled_reads(data_root, "a").exists() and not list(data_root.rglob("*.partial"))


@pytest.mark.parametrize(
    ("lines", "message"),
    [
        ([row("chr22", 10, 1, 2), row("chr22", 10, 1, 2)], "D5a.meth.gz: a site is listed more than once"),
        ([row("chr22", 10, 1, 2, strand="-")], "D5a.meth.gz: rows with strand"),
        ([row("chr22", 10, 1, 2, context="CHG")], "D5a.meth.gz: rows with context"),
        (["chr22\t10\t+\tCpG\t0.3\t2\n"], "D5a.meth.gz: 1 rows where level x depth is not a count"),
    ],
)
def test_a_bad_row_stops_the_run_and_writes_nothing(tmp_path, lines, message):
    samples = made_up_samples()
    samples["D5a"] = lines
    write_archive(tmp_path, samples)
    write_sites(tmp_path)
    with pytest.raises(ValueError, match=message):
        mpr.run(tmp_path, report=quiet)
    assert not list(tmp_path.rglob("*pooledreads*"))


def test_sample_files_can_be_read_a_row_at_a_time(data_root, monkeypatch):
    whole = mpr.run(data_root, report=quiet).read_text()
    monkeypatch.setattr(mpr, "ROWS_AT_A_TIME", 1)
    assert mpr.run(data_root, report=quiet).read_text() == whole
    samples = made_up_samples()
    samples["D5a"] = [row("chr22", 10, 1, 2), row("chr22", 50, 0, 0), row("chr22", 10, 0, 0)]  # twice, in two pieces
    write_archive(data_root, samples)
    with pytest.raises(ValueError, match="listed more than once"):
        mpr.run(data_root, report=quiet)


def test_two_sites_at_one_chm13_position_are_refused(data_root):
    write_sites(data_root, "a", reads=[0, 12, 22, 3, 22], sites=[*SITES, ("22", 300, "22", 10, "+")])
    with pytest.raises(ValueError, match="two sites of the table are at one position"):
        mpr.run(data_root, report=quiet)
    write_sites(data_root, "a", reads=[0, 12, 22, 3, 0], sites=[*SITES, ("22", 300, "22_KI270731v1_random", 10, "+")])
    with pytest.raises(ValueError, match="on no chromosome of T2T-CHM13"):
        mpr.run(data_root, report=quiet)


def test_a_trial_on_some_chromosomes_writes_elsewhere(data_root):
    with pytest.raises(ValueError, match="needs out_dir"):
        mpr.run(data_root, chromosomes=["22"], report=quiet)
    with pytest.raises(ValueError, match="chromosomes must be among"):
        mpr.run(data_root, chromosomes=["23"], report=quiet, out_dir=data_root / "trial")
    with pytest.raises(ValueError, match="no CpG site"):
        mpr.run(data_root, chromosomes=["5"], report=quiet, out_dir=data_root / "trial")
    path = mpr.run(data_root, chromosomes=["22"], report=quiet, out_dir=data_root / "trial")
    assert path == data_root / "trial" / "methylation_CpGsites_a_GRCh38_pooledreads.csv"
    assert path.read_text().splitlines() == [HEADER, "22,40,7,12", "22,110,12,22"]
    assert not regions.methylation_pooled_reads(data_root, "a").exists()


def test_missing_inputs_are_reported(tmp_path):
    write_archive(tmp_path, made_up_samples())
    with pytest.raises(FileNotFoundError, match="methylation_CpGsites_a_GRCh38.csv is missing"):
        mpr.run(tmp_path, report=quiet)
    write_sites(tmp_path)
    regions.methylation_archive(tmp_path).unlink()
    with pytest.raises(FileNotFoundError, match="GSE222340_RAW.tar is missing"):
        mpr.run(tmp_path, report=quiet)
    path = write_sites(tmp_path)
    path.write_text(path.read_text().replace("chm13_position", "old_position", 1))
    write_archive(tmp_path, made_up_samples())
    with pytest.raises(ValueError, match="has no column chm13_position"):
        mpr.run(tmp_path, report=quiet)


def test_cli(data_root):
    runner = CliRunner()
    result = runner.invoke(main, ["methylation-pooled-reads", "--data-root", str(data_root)])
    assert result.exit_code == 0, result.output
    assert "10 samples, 4 sites, 3 with reads" in result.output
    assert regions.methylation_pooled_reads(data_root, "a").read_text().splitlines()[1:] == POOLED["a"]
    result = runner.invoke(main, ["methylation-pooled-reads", "--data-root", str(data_root), "--samples", "ab", "--chrm", "X", "--out-dir", str(data_root / "t")])
    assert result.exit_code == 0, result.output
    assert (data_root / "t" / "methylation_CpGsites_ab_GRCh38_pooledreads.csv").read_text().splitlines()[1:] == ["X,7,102,103"]
    refused = runner.invoke(main, ["methylation-pooled-reads", "--data-root", str(data_root), "--chrm", "22"])
    assert refused.exit_code != 0 and "needs out_dir" in str(refused.exception)
