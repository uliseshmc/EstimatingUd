"""Tests of ``ud methylation-windows`` on a made-up archive of 20 samples (no real data)."""

import gzip
import io
import tarfile

import numpy
import pandas
import pytest
from click.testing import CliRunner

from estimating_ud import regions
from estimating_ud.cli import main
from estimating_ud.deSenaMethylation import methylation_windows as mw

WINDOW = 100


def row(chrom, pos, methylated, depth, strand="+", context="CpG"):
    """One line of a sample file; the level is written with six significant digits, as in the real files."""
    level = f"{methylated / depth:.6g}" if depth else "0"
    return f"{chrom}\t{pos}\t{strand}\t{context}\t{level}\t{depth}\n"


def made_up_samples():
    """sample name -> lines. Every sample has one CpG at 10 with 1 of 2 reads methylated."""
    samples = {f"D{donor}{time}": [row("chr22", 10, 1, 2)] for donor in range(1, 11) for time in "ab"}
    samples["D1a"] = [
        row("chr2", 50, 100, 100),  # other chromosomes whose names start like chr22, or that chr22 starts like
        row("chr21", 50, 100, 100),
        row("chr22_KI270731v1_random", 50, 100, 100),
        row("chr22", 250, 2, 3),  # level 0.666667
        row("chr22", 100, 9, 10),  # first position of window 1, written after a later position
        row("chr22", 99, 0, 0),  # no read: last position of window 0
        row("chr22", 10, 1, 2),
        row("chr22", 450, 0, 0),  # the only CpG of window 4 has no read
        row("chr22", 520, 411, 1234),  # level 0.333063; the last, partial window
    ]
    samples["D10a"] = [
        row("chr22", 10, 1, 2),
        row("chr22", 100, 10, 90),  # with D1a: (9 + 10) / (10 + 90) = 0.19, not the mean of 0.9 and 0.111
        row("chr22", 130, 0, 0),  # a position no other sample lists
    ]
    return samples


def write_archive(data_root, samples, extra_members=()):
    path = regions.methylation_archive(data_root)
    path.parent.mkdir(parents=True, exist_ok=True)
    with tarfile.open(path, "w") as archive:
        members = [(f"GSM{6921246 + i}_{name}.meth.gz", "".join(lines)) for i, (name, lines) in enumerate(samples.items())]
        for name, text in [*members, *extra_members]:
            payload = gzip.compress(text.encode())
            info = tarfile.TarInfo(name)
            info.size = len(payload)
            archive.addfile(info, io.BytesIO(payload))
    return path


@pytest.fixture
def tables(tmp_path):
    write_archive(tmp_path, made_up_samples())
    paths = mw.run("22", tmp_path, window=WINDOW, report=lambda message: None)
    assert paths == [regions.methylation_table(tmp_path, "22", WINDOW, name) for name in regions.METHYLATION_TABLES]
    return {name: pandas.read_csv(path) for name, path in zip(regions.METHYLATION_TABLES, paths)}


def test_sample_names_are_parsed_as_donor_and_time_point():
    names = [f"GSM{i}_D{donor}{time}.meth.gz" for i, (donor, time) in enumerate((d, t) for d in range(1, 11) for t in "ab")]
    samples = mw.samples_of(names)
    assert list(samples["sample"][:10]) == [f"D{d}a" for d in range(1, 11)]
    assert list(samples["sample"][10:]) == [f"D{d}b" for d in range(1, 11)]
    d10 = samples[samples["donor"] == 10]
    assert list(d10["sample"]) == ["D10a", "D10b"]
    assert list(d10["age"]) == ["younger", "older"]
    assert len(samples[samples["donor"] == 1]) == 2


@pytest.mark.parametrize(
    ("change", "message"),
    [
        (lambda names: names[:-1], "without a time point 'b'"),
        (lambda names: [*names, "README.txt"], "is not named"),
        (lambda names: [*names, "GSM1_D1a.meth.gz"], "listed twice"),
        (lambda names: [n for n in names if "_D10" not in n], "expected 10 donors"),
    ],
)
def test_incomplete_sample_sets_are_refused(change, message):
    names = [f"GSM{100 + 2 * d + (t == 'b')}_D{d}{t}.meth.gz" for d in range(1, 11) for t in "ab"]
    with pytest.raises(ValueError, match=message):
        mw.samples_of(change(names))


def test_methylated_reads_are_recovered_from_six_digit_levels():
    level = numpy.array([0.666667, 0.333063, 0.6, 0.0, 1.0, 0.0])
    depth = numpy.array([3, 1234, 5, 0, 7, 4])
    assert mw.methylated_reads(level, depth).tolist() == [2, 411, 3, 0, 7, 0]


@pytest.mark.parametrize(("level", "depth"), [(0.3, 5), (1.2, 5), (-0.2, 5), (0.5, mw.MAX_DEPTH + 2), (0.5, -2)])
def test_levels_that_are_not_a_read_count_are_refused(level, depth):
    with pytest.raises(ValueError, match="not a count of methylated reads"):
        mw.methylated_reads(numpy.array([1.0, level]), numpy.array([4, depth]))


def test_persample_windows(tables):
    d1a = tables["persample"][tables["persample"]["sample"] == "D1a"].reset_index(drop=True)
    assert d1a["window_start"].tolist() == [0, 100, 200, 300, 400, 500]
    assert d1a["window_end"].tolist() == [100, 200, 300, 400, 500, 521]
    assert d1a["partial_window"].tolist() == [False] * 5 + [True]
    assert d1a["cpgs_listed"].tolist() == [2, 1, 1, 0, 1, 1]
    assert d1a["cpgs_covered"].tolist() == [1, 1, 1, 0, 0, 1]
    assert d1a["methylated_reads"].tolist() == [1, 9, 2, 0, 0, 411]
    assert d1a["reads"].tolist() == [2, 10, 3, 0, 0, 1234]
    expected = [0.5, 0.9, 2 / 3, numpy.nan, numpy.nan, 411 / 1234]
    numpy.testing.assert_allclose(d1a["methylation"], expected, rtol=1e-12, atol=0, equal_nan=True)
    # every sample is on the same windows, also one whose last CpG is in the first
    assert (tables["persample"].groupby("sample").size() == 6).all()
    assert len(tables["persample"]) == 20 * 6


def test_mean_windows_weigh_every_sample_the_same(tables):
    mean = tables["mean"]
    assert mean["time_point"].unique().tolist() == ["both", "a", "b"]
    assert len(mean) == 3 * 6

    younger = mean[mean["time_point"] == "a"].reset_index(drop=True)
    assert younger["age"].unique().tolist() == ["younger"]
    assert younger["samples"].unique().tolist() == [10]
    assert younger["window_start"].tolist() == [0, 100, 200, 300, 400, 500]
    assert younger["samples_with_reads"].tolist() == [10, 2, 1, 0, 0, 1]
    # positions 100 (two samples) and 130 (one sample, no read) make two CpGs, one of them covered
    assert younger["cpgs_listed"].tolist() == [2, 2, 1, 0, 1, 1]
    assert younger["cpgs_covered"].tolist() == [1, 1, 1, 0, 0, 1]
    assert younger["reads"].tolist() == [20, 100, 3, 0, 0, 1234]
    # a value only where all ten samples have reads: window 1 has two of them, so none
    numpy.testing.assert_allclose(younger["methylation"], [0.5] + [numpy.nan] * 5, rtol=1e-12, atol=0, equal_nan=True)

    older = mean[mean["time_point"] == "b"].reset_index(drop=True)
    assert older["age"].unique().tolist() == ["older"]
    assert older["window_end"].tolist() == younger["window_end"].tolist()
    assert older["reads"].tolist() == [20, 0, 0, 0, 0, 0]
    assert older["methylation"].isna().tolist() == [False, True, True, True, True, True]

    both = mean[mean["time_point"] == "both"].reset_index(drop=True)
    assert both["age"].unique().tolist() == ["both"]
    assert both["samples"].unique().tolist() == [20]
    assert both["samples_with_reads"].tolist() == [20, 2, 1, 0, 0, 1]
    assert both["reads"].tolist() == [40, 100, 3, 0, 0, 1234]
    numpy.testing.assert_allclose(both["methylation"], [0.5] + [numpy.nan] * 5, rtol=1e-12, atol=0, equal_nan=True)


def test_the_mean_is_not_weighted_by_reads(tmp_path):
    """Two samples of a time point with 9 of 10 and 10 of 90 reads methylated: 0.5056, not 19 / 100."""
    samples = {f"D{donor}{time}": [row("chr22", 10, 1, 2)] for donor in range(1, 11) for time in "ab"}
    samples["D1a"] = [row("chr22", 10, 9, 10)]
    samples["D10a"] = [row("chr22", 10, 10, 90)]
    write_archive(tmp_path, samples)
    mw.run("22", tmp_path, window=WINDOW, report=lambda text: None)
    mean = pandas.read_csv(regions.methylation_table(tmp_path, "22", WINDOW, "mean")).set_index("time_point")
    assert mean.loc["a", "methylation"] == pytest.approx((0.9 + 10 / 90 + 8 * 0.5) / 10, rel=1e-12)
    assert mean.loc["b", "methylation"] == pytest.approx(0.5, rel=1e-12)
    assert mean.loc["both", "methylation"] == pytest.approx((0.9 + 10 / 90 + 18 * 0.5) / 20, rel=1e-12)
    assert mean.loc["a", "reads"] == 10 + 90 + 8 * 2


def test_sample_totals_and_read_shares(tables):
    samples = tables["samples"].set_index("sample")
    assert len(samples) == 20
    assert samples.loc["D1a", ["cpgs_listed", "cpgs_covered", "methylated_reads", "reads"]].tolist() == [6, 4, 423, 1249]
    assert samples.loc["D10a", "reads"] == 92
    total_younger = 1249 + 92 + 8 * 2
    assert samples.loc["D1a", "share_of_time_point_reads"] == pytest.approx(1249 / total_younger, rel=1e-12)
    assert samples.groupby("time_point")["share_of_time_point_reads"].sum().tolist() == pytest.approx([1, 1])
    assert samples.loc["D3b", "share_of_time_point_reads"] == pytest.approx(0.1)


@pytest.mark.parametrize(
    ("bad_row", "message"),
    [
        (row("chr22", 700, 1, 2, context="CHH"), "context"),
        (row("chr22", 700, 1, 2, strand="-"), "strand"),
        ("chr22\t700\t+\tCpG\t0.3\t5\n", "not a count of methylated reads"),
        (row("chr22", 10, 1, 2), "more than once"),
    ],
)
def test_a_bad_row_stops_the_run_and_writes_nothing(tmp_path, bad_row, message):
    samples = made_up_samples()
    samples["D4b"].append(bad_row)
    write_archive(tmp_path, samples)
    with pytest.raises(ValueError, match=message) as error:
        mw.run("22", tmp_path, window=WINDOW, report=lambda text: None)
    assert "D4b.meth.gz" in str(error.value)
    assert not regions.methylation_bychromosome_dir(tmp_path).exists()


def test_a_bad_row_of_another_chromosome_is_not_read(tmp_path):
    samples = made_up_samples()
    samples["D4b"].append(row("chr21", 700, 1, 2, context="CHH"))
    write_archive(tmp_path, samples)
    assert len(mw.run("22", tmp_path, window=WINDOW, report=lambda text: None)) == 3


def test_cli_writes_the_three_tables(tmp_path):
    write_archive(tmp_path, made_up_samples())
    result = CliRunner().invoke(main, ["methylation-windows", "--chrm", "22", "--window", str(WINDOW), "--data-root", str(tmp_path)])
    assert result.exit_code == 0, result.output
    assert "the samples list between 1 and 6 CpGs on chr22" in result.output
    for name in regions.METHYLATION_TABLES:
        path = regions.methylation_table(tmp_path, "22", WINDOW, name)
        assert path.is_file()
        assert str(path) in result.output


def test_paper_bins_are_averaged_per_time_point_with_equal_weights(tmp_path):
    path = tmp_path / "sample_10kb_bins.txt"
    path.write_text(
        "D1a\tD1b\tD10a\tD10b\n"
        "chr2:0:10000:X0\t0.9\t0.9\t0.9\t0.9\n"
        "chr22:0:10000:X1\t0.2\t0.5\t0.4\t0.7\n"
        "chr22:20000:24926:X2\t0.8\t0.6\tNA\t1\n"
        "chr22_random:0:10000:X3\t0.1\t0.1\t0.1\t0.1\n"
    )
    means = mw.paper_time_point_means(path, "22")
    assert means["time_point"].tolist() == ["a", "a", "b", "b"]
    assert means["age"].tolist() == ["younger", "younger", "older", "older"]
    assert means["window_start"].tolist() == [0, 20000, 0, 20000]
    assert means["window_end"].tolist() == [10000, 24926, 10000, 24926]
    assert means["samples"].tolist() == [2, 1, 2, 2]
    assert means["methylation"].tolist() == pytest.approx([0.3, 0.8, 0.6, 0.8], rel=1e-12)
    with pytest.raises(ValueError, match="no bin of chr21"):
        mw.paper_time_point_means(path, "21")

    # every sample of the file, whatever its time point; chr22_random is not chr22
    every = mw.paper_sample_means(path, ["22"])
    assert every["chromosome"].tolist() == ["22", "22"]
    assert every["window_start"].tolist() == [0, 20000]
    assert every["samples"].tolist() == [4, 3]
    assert every["methylation"].tolist() == pytest.approx([0.45, 0.8], rel=1e-12)
    assert mw.paper_sample_means(path)["chromosome"].tolist() == ["2", "22", "22", "22_random"]
    assert mw.paper_sample_means(path, ["2", "22"])["methylation"].tolist() == pytest.approx([0.9, 0.45, 0.8])
    with pytest.raises(ValueError, match="no bin of chr21"):
        mw.paper_sample_means(path, ["22", "21"])


def test_paper_bins_with_an_unknown_column_are_refused(tmp_path):
    path = tmp_path / "sample_10kb_bins.txt"
    path.write_text("D1a\tD1c\nchr22:0:10000:X1\t0.2\t0.5\n")
    with pytest.raises(ValueError, match="'D1c' is not named"):
        mw.paper_time_point_means(path, "22")


def test_several_window_sizes_in_one_run_equal_separate_runs(tmp_path):
    write_archive(tmp_path / "together", made_up_samples())
    write_archive(tmp_path / "apart", made_up_samples())
    quiet = lambda text: None  # noqa: E731
    paths = mw.run("22", tmp_path / "together", window=[100, 50, 100], report=quiet)
    assert [path.name for path in paths] == [f"chrm22_window{size}_{name}.csv" for size in (100, 50) for name in regions.METHYLATION_TABLES]
    for size in (100, 50):
        for apart in mw.run("22", tmp_path / "apart", window=size, report=quiet):
            assert apart.read_text() == (regions.methylation_bychromosome_dir(tmp_path / "together") / apart.name).read_text()
    with pytest.raises(ValueError, match="window sizes"):
        mw.run("22", tmp_path / "together", window=[100, 0], report=quiet)


def test_cli_takes_several_windows(tmp_path):
    write_archive(tmp_path, made_up_samples())
    args = ["methylation-windows", "--chrm", "22", "--window", "100", "--window", "50", "--data-root", str(tmp_path)]
    result = CliRunner().invoke(main, args)
    assert result.exit_code == 0, result.output
    for size in (100, 50):
        assert regions.methylation_table(tmp_path, "22", size, "mean").is_file()


def test_cpg_windows_only_keeps_the_rows_of_the_windows_that_list_a_cpg(tmp_path):
    """The same values as the mean table, without window 3, where no sample lists a CpG."""
    write_archive(tmp_path, made_up_samples())
    quiet = lambda text: None  # noqa: E731
    mw.run("22", tmp_path, window=WINDOW, report=quiet)
    paths = mw.run("22", tmp_path, window=WINDOW, report=quiet, cpg_windows_only=True)
    assert [path.name for path in paths] == ["chrm22_window100_mean_cpgwindows.csv", "chrm22_window100_samples.csv"]

    full = pandas.read_csv(regions.methylation_table(tmp_path, "22", WINDOW, "mean"))
    kept = pandas.read_csv(regions.methylation_table(tmp_path, "22", WINDOW, "mean_cpgwindows"))
    assert kept["time_point"].unique().tolist() == ["both", "a", "b"]
    assert kept[kept["time_point"] == "both"]["window_start"].tolist() == [0, 100, 200, 400, 500]
    assert kept[kept["time_point"] == "both"]["window_end"].tolist() == [100, 200, 300, 500, 521]
    # the windows are those a sample of any time point lists: the older samples list only window 0
    older = kept[kept["time_point"] == "b"]
    assert older["window_start"].tolist() == [0, 100, 200, 400, 500]
    assert older["cpgs_listed"].tolist() == [1, 0, 0, 0, 0]
    # window 4 stays: its only CpG has no read, but it is listed
    assert kept[(kept["time_point"] == "both") & (kept["window_start"] == 400)]["reads"].tolist() == [0]
    # the fewest reads of a sample: 2 in window 0, where every sample has them, and 0 elsewhere
    assert kept["min_reads"].tolist() == [2, 0, 0, 0, 0] * 3
    assert kept.columns.tolist() == [*full.columns[:-1], "min_reads", "methylation"]
    expected = full[full["window_start"] != 300].reset_index(drop=True)
    pandas.testing.assert_frame_equal(kept.drop(columns="min_reads"), expected, check_exact=True)


def test_cpg_windows_of_10_bp(tmp_path):
    """Windows far smaller than the distance between CpGs: one row per window that lists one."""
    write_archive(tmp_path, made_up_samples())
    quiet = lambda text: None  # noqa: E731
    mw.run("22", tmp_path, window=10, report=quiet)
    mw.run("22", tmp_path, window=10, report=quiet, cpg_windows_only=True)
    full = pandas.read_csv(regions.methylation_table(tmp_path, "22", 10, "mean"))
    kept = pandas.read_csv(regions.methylation_table(tmp_path, "22", 10, "mean_cpgwindows"))
    both = kept[kept["time_point"] == "both"]
    # positions 10, 99, 100, 130, 250, 450 and 520
    assert both["window_start"].tolist() == [10, 90, 100, 130, 250, 450, 520]
    assert both["window_end"].tolist() == [20, 100, 110, 140, 260, 460, 521]
    assert both["partial_window"].tolist() == [False] * 6 + [True]
    assert both["samples_with_reads"].tolist() == [20, 0, 2, 0, 1, 0, 1]
    numpy.testing.assert_allclose(both["methylation"], [0.5] + [numpy.nan] * 6, rtol=1e-12, atol=0, equal_nan=True)
    listed = full.loc[(full["time_point"] == "both") & (full["cpgs_listed"] > 0), "window_start"]
    expected = full[full["window_start"].isin(listed)].reset_index(drop=True)
    assert len(full) == 3 * 53 and len(kept) == 3 * 7
    pandas.testing.assert_frame_equal(kept.drop(columns="min_reads"), expected, check_exact=True)


def test_windows_of_1_are_the_cpg_sites(tmp_path):
    """One row per position a sample lists: the mean of the samples that have reads there, and the fewest reads of one."""
    samples = {f"D{donor}{time}": [row("chr22", 10, 3, 6), row("chr22", 40, 1, 2)] for donor in range(1, 11) for time in "ab"}
    samples["D1a"] = [row("chr22", 10, 5, 5), row("chr22", 40, 0, 7), row("chr22", 11, 1, 9)]
    samples["D2b"] = [row("chr22", 10, 0, 8), row("chr22", 40, 0, 0)]
    write_archive(tmp_path, samples)
    paths = mw.run("22", tmp_path, window=1, report=lambda text: None, cpg_windows_only=True)
    assert [path.name for path in paths] == ["chrm22_window1_mean_cpgwindows.csv", "chrm22_window1_samples.csv"]
    sites = pandas.read_csv(paths[0])
    for group in ("both", "a", "b"):
        of_group = sites[sites["time_point"] == group]
        assert of_group["window_start"].tolist() == [10, 11, 40]
        assert of_group["window_end"].tolist() == [11, 12, 41]
        assert not of_group["partial_window"].any()
    both = sites[sites["time_point"] == "both"].set_index("window_start")
    assert both["cpgs_listed"].tolist() == [1, 1, 1]
    assert both["cpgs_covered"].tolist() == [1, 1, 1]
    assert both["samples_with_reads"].tolist() == [20, 1, 19]
    assert both["reads"].tolist() == [5 + 8 + 18 * 6, 9, 7 + 18 * 2]
    # site 10 has at least 5 reads in every sample; site 40 has 2 in most and none in D2b
    assert both["min_reads"].tolist() == [5, 0, 0]
    # a site has a value where any sample has reads: 11 from D1a alone, 40 from the 19 samples other than D2b
    expected = [(1 + 0 + 18 * 0.5) / 20, 1 / 9, (0 + 18 * 0.5) / 19]
    assert both["methylation"].to_numpy() == pytest.approx(expected, rel=1e-12)
    younger = sites[sites["time_point"] == "a"].set_index("window_start")
    assert younger["samples_with_reads"].tolist() == [10, 1, 10]
    assert younger["min_reads"].tolist() == [5, 0, 2]
    assert younger["methylation"].to_numpy() == pytest.approx([(1 + 9 * 0.5) / 10, 1 / 9, (0 + 9 * 0.5) / 10], rel=1e-12)
    older = sites[sites["time_point"] == "b"].set_index("window_start")
    assert older["samples_with_reads"].tolist() == [10, 0, 9]
    assert older["min_reads"].tolist() == [6, 0, 0]
    assert older["cpgs_listed"].tolist() == [1, 0, 1]
    # no value only where no sample of the group has a read: none of time point b lists 11
    assert older["methylation"].to_numpy() == pytest.approx([(0 + 9 * 0.5) / 10, numpy.nan, 0.5], rel=1e-12, nan_ok=True)


def test_windows_keep_the_rule_of_every_sample(tmp_path):
    """Only the CpG sites take the mean of the samples that have reads: windows of 2 of the same data do not."""
    samples = {f"D{donor}{time}": [row("chr22", 10, 3, 6), row("chr22", 40, 1, 2)] for donor in range(1, 11) for time in "ab"}
    samples["D2b"] = [row("chr22", 10, 0, 8), row("chr22", 40, 0, 0)]
    write_archive(tmp_path, samples)
    quiet = lambda text: None  # noqa: E731
    for size, with_value in ((1, [True, True]), (2, [True, False])):
        table = pandas.read_csv(mw.run("22", tmp_path, window=size, report=quiet, cpg_windows_only=True)[0])
        both = table[table["time_point"] == "both"]
        assert both["samples_with_reads"].tolist() == [20, 19]
        assert both["methylation"].notna().tolist() == with_value


def test_cpg_windows_only_writes_no_persample_table(tmp_path):
    write_archive(tmp_path, made_up_samples())
    args = ["methylation-windows", "--chrm", "22", "--window", "10", "--window", "50", "--cpg-windows-only"]
    result = CliRunner().invoke(main, [*args, "--data-root", str(tmp_path)])
    assert result.exit_code == 0, result.output
    names = sorted(path.name for path in regions.methylation_bychromosome_dir(tmp_path).iterdir())
    assert names == sorted(f"chrm22_window{size}_{name}.csv" for size in (10, 50) for name in regions.METHYLATION_CPG_TABLES)
    with pytest.raises(ValueError, match="table must be one of"):
        regions.methylation_table(tmp_path, "22", 10, "pooled")


def test_layout_of_the_methylation_folder(tmp_path):
    top = tmp_path / "methylation_coordinates"
    main = top / "intermediate_files"
    assert regions.methylation_dir(tmp_path) == top
    assert regions.methylation_intermediate_dir(tmp_path) == main
    # the tables computed on the way are in intermediate_files/; the final tables, the archive, the
    # summary and liftover_data/ stay in the folder itself (user's decision, 2026-12-16)
    assert regions.methylation_cpg_regions(tmp_path, "a").parent == top
    assert regions.methylation_grch38_windows(tmp_path, "a", 1000).parent == top
    assert regions.methylation_level_windows(tmp_path, "low", "a").parent == top
    assert regions.methylation_level_windows(tmp_path, "high", "a").parent == top
    assert regions.methylation_archive(tmp_path) == top / "GSE222340_RAW.tar"
    assert regions.methylation_cpg_regions_summary(tmp_path, "a").parent == top
    assert regions.methylation_liftover_dir(tmp_path) == top / "liftover_data"
    for other in (
        regions.methylation_cpg_sites(tmp_path, "a"),
        regions.methylation_cpg_sites_grch38(tmp_path, "a"),
        regions.methylation_pooled_reads(tmp_path, "a"),
        regions.methylation_bychromosome_dir(tmp_path),
    ):
        assert other.parent == main, other
    assert regions.methylation_cpg_sites(tmp_path, "ab") == main / "methylation_CpGsites_ab_CHM13.csv"
    assert regions.methylation_cpg_sites(tmp_path, "a") == main / "methylation_CpGsites_a_CHM13.csv"
    assert regions.methylation_cpg_sites(tmp_path, "b") == main / "methylation_CpGsites_b_CHM13.csv"
    assert regions.methylation_table(tmp_path, "22", 1, "mean_cpgwindows") == main / "bychromosome" / "chrm22_window1_mean_cpgwindows.csv"
    assert regions.methylation_paper_bed(tmp_path).parent == main / "bychromosome"
    assert regions.methylation_paper_sample_bins(tmp_path).parent == main / "bychromosome"


def sites_archive(data_root):
    """The made-up samples on chr22 and on chr21, where D1a alone also has CpGs at 7 and at 50."""
    samples = made_up_samples()
    for name, lines in samples.items():
        lines.append(row("chr21", 30, 3, 4))
    samples["D1a"].append(row("chr21", 7, 1, 1))
    write_archive(data_root, samples)


def test_cpg_sites_of_several_chromosomes_in_one_table_per_group(tmp_path):
    sites_archive(tmp_path)
    quiet = lambda text: None  # noqa: E731
    for chrm in ("22", "21"):
        mw.run(chrm, tmp_path, window=1, report=quiet, cpg_windows_only=True)
    messages = []
    paths = mw.write_cpg_sites(tmp_path, chromosomes=("21", "22"), report=messages.append)
    assert paths == [regions.methylation_cpg_sites(tmp_path, samples) for samples in ("ab", "a", "b")]
    assert not list(tmp_path.rglob("*.partial"))
    assert messages == ["chromosome 21: 3 CpG sites", "chromosome 22: 7 CpG sites"]

    two = (0.9 + 10 / 90) / 2  # 22:100 has reads in D1a and D10a only
    expected = {
        "ab": {
            "samples_with_reads": [1, 20, 1, 20, 0, 2, 0, 1, 0, 1],
            "min_reads": [0, 4, 0, 2, 0, 0, 0, 0, 0, 0],
            "reads": [1, 80, 100, 40, 0, 100, 0, 3, 0, 1234],
            # a value wherever a sample has reads, not only where all 20 have
            "methylation": [1, 0.75, 1, 0.5, numpy.nan, two, numpy.nan, 2 / 3, numpy.nan, 411 / 1234],
        },
        "a": {
            "samples_with_reads": [1, 10, 1, 10, 0, 2, 0, 1, 0, 1],
            "min_reads": [0, 4, 0, 2, 0, 0, 0, 0, 0, 0],
            "reads": [1, 40, 100, 20, 0, 100, 0, 3, 0, 1234],
            "methylation": [1, 0.75, 1, 0.5, numpy.nan, two, numpy.nan, 2 / 3, numpy.nan, 411 / 1234],
        },
        "b": {  # the samples of time point b have reads at 21:30 and 22:10 only, and the table lists every site
            "samples_with_reads": [0, 10, 0, 10, 0, 0, 0, 0, 0, 0],
            "min_reads": [0, 4, 0, 2, 0, 0, 0, 0, 0, 0],
            "reads": [0, 40, 0, 20, 0, 0, 0, 0, 0, 0],
            "methylation": [numpy.nan, 0.75, numpy.nan, 0.5] + [numpy.nan] * 6,
        },
    }
    for samples, path in zip(expected, paths):
        sites = pandas.read_csv(path, dtype={"chromosome": str})
        assert list(sites.columns) == list(mw.CPG_SITE_COLUMNS)
        assert sites["chromosome"].tolist() == ["21"] * 3 + ["22"] * 7
        assert sites["position"].tolist() == [7, 30, 50, 10, 99, 100, 130, 250, 450, 520]
        for column in ("samples_with_reads", "min_reads", "reads"):
            assert sites[column].tolist() == expected[samples][column], (samples, column)
        numpy.testing.assert_allclose(sites["methylation"], expected[samples]["methylation"], rtol=1e-12, atol=0, equal_nan=True)

        # the rows are those of the per-chromosome tables, text for text
        text = pandas.read_csv(path, dtype=str, keep_default_na=False)
        for chrm in ("21", "22"):
            source = pandas.read_csv(regions.methylation_table(tmp_path, chrm, 1, "mean_cpgwindows"), dtype=str, keep_default_na=False)
            source = source[source["time_point"] == regions.METHYLATION_SITE_SAMPLES[samples]]
            of_chromosome = text[text["chromosome"] == chrm]
            assert of_chromosome["position"].tolist() == source["window_start"].tolist()
            for column in ("samples_with_reads", "min_reads", "reads", "methylation"):
                assert of_chromosome[column].tolist() == source[column].tolist()


def test_cpg_sites_need_the_table_of_every_chromosome(tmp_path):
    sites_archive(tmp_path)
    mw.run("22", tmp_path, window=1, report=lambda text: None, cpg_windows_only=True)
    with pytest.raises(FileNotFoundError, match="chromosomes 21"):
        mw.write_cpg_sites(tmp_path, chromosomes=("21", "22"), report=lambda text: None)
    assert not any(regions.methylation_cpg_sites(tmp_path, samples).exists() for samples in regions.METHYLATION_SITE_SAMPLES)


def test_cpg_sites_refuse_a_table_of_the_earlier_rule(tmp_path):
    """A per-chromosome table with a site that has reads and no value was written before 2026-12-15."""
    sites_archive(tmp_path)
    quiet = lambda text: None  # noqa: E731
    for chrm in ("22", "21"):
        mw.run(chrm, tmp_path, window=1, report=quiet, cpg_windows_only=True)
    earlier = mw.write_cpg_sites(tmp_path, chromosomes=("21", "22"), report=quiet)
    kept = [path.read_text() for path in earlier]
    source = regions.methylation_table(tmp_path, "22", 1, "mean_cpgwindows")
    table = pandas.read_csv(source, dtype=str, keep_default_na=False)
    table.loc[table["samples_with_reads"].astype(int).between(1, 19), "methylation"] = ""
    table.to_csv(source, index=False)
    with pytest.raises(ValueError, match="written with the earlier rule"):
        mw.write_cpg_sites(tmp_path, chromosomes=("21", "22"), report=quiet)
    assert [path.read_text() for path in earlier] == kept  # the tables of the run before are untouched
    assert not list(tmp_path.rglob("*.partial"))


def test_cli_writes_the_cpg_sites(tmp_path):
    write_archive(tmp_path, made_up_samples())
    result = CliRunner().invoke(main, ["methylation-cpg-sites", "--data-root", str(tmp_path)])
    assert result.exit_code != 0
    assert "no window-1 mean_cpgwindows table" in str(result.exception)
