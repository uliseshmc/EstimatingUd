"""Tests of ``ud methylation-cpg-regions`` on a made-up genome, made-up regions and a made-up methylation table."""

import numpy
import pandas
import pytest
from click.testing import CliRunner

from estimating_ud import regions, triplet_coords
from estimating_ud.cli import main
from estimating_ud.deSenaMethylation import methylation_cpg_regions as mcr
from estimating_ud.triplet_coords import Block

NAMES = {"dtype": {"chromosome": str}}  # without it pandas reads 1-22 as numbers

#                 0         1         2         3
#                 0123456789012345678901234567890123456789
SEQUENCE_22 = b"AACGAAAAACGAAAACGAAACGAAAAAAAAAAACGAAACG"
# CG at 2 (cds), 9 (C in cds, G in introns), 15 (introns), 20 (distalIG), 33 (intergenic_RNA), 38 (the last two bases)
BLOCKS_22 = {"cds": [Block(0, 10)], "introns": [Block(10, 20)], "distalIG": [Block(20, 31)], "intergenic_RNA": [Block(31, 40)]}
SEQUENCE_X = b"AAAACGAAGCCA"  # one CG, at 4; no site of the methylation table
BLOCKS_X = {"utr3": [Block(0, 6, -1)], "other": [Block(6, 12)]}
SEQUENCES = {**{name: b"AAAA" for name in regions.CHROMOSOMES}, "22": SEQUENCE_22, "X": SEQUENCE_X}
BLOCKS = {"22": BLOCKS_22, "X": BLOCKS_X}

# the methylation table: (chromosome, position) -> samples_with_reads, min_reads, reads, methylation as text
SITES = {
    ("22", 2): (10, 2, 42, "0.6883333333333332"),
    ("22", 9): (7, 0, 24, "0.5"),
    ("22", 20): (0, 0, 0, ""),  # listed, and no sample of the group has a read
    ("22", 38): (10, 5, 80, "1.0"),
}


def genome(name):
    return numpy.frombuffer(SEQUENCES[str(name)], dtype=numpy.uint8)


def blocks_of(name, length):
    """The eleven regions, in the order of ``triplet_coords``; a chromosome without made-up regions is all ``other``."""
    given = BLOCKS.get(str(name), {"other": [Block(0, length)]})
    return {region: given.get(region, []) for region in triplet_coords.REGIONS}


def write_table(data_root, sites=SITES, samples="a"):
    path = regions.methylation_cpg_sites_grch38(data_root, samples)
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = ["chromosome,position,chm13_chromosome,chm13_position,strand,samples_with_reads,min_reads,reads,methylation"]
    lines += [f"{chrm},{position},{chrm},{position + 1000},+,{n},{fewest},{reads},{level}" for (chrm, position), (n, fewest, reads, level) in sites.items()]
    path.write_text("\n".join(lines) + "\n")
    return path


def annotate(data_root, **kwargs):
    kwargs = {"samples": "a", "report": lambda line: None, "genome": genome, "blocks_of": blocks_of, **kwargs}
    return mcr.run(data_root, **kwargs)


def test_paths(tmp_path):
    folder = tmp_path / "methylation_coordinates"
    assert regions.methylation_cpg_regions(tmp_path, "a") == folder / "CpGs_GRCh38_regions_methylation_a.csv"
    assert regions.methylation_cpg_regions(tmp_path, "ab") == folder / "CpGs_GRCh38_regions_methylation_ab.csv"
    with pytest.raises(ValueError, match="samples must be one of"):
        regions.methylation_cpg_regions(tmp_path, "both")
    assert regions.methylation_cpg_regions_summary(tmp_path, "b") == folder / "CpGs_GRCh38_regions_methylation_b_summary.csv"
    with pytest.raises(ValueError, match="samples must be one of"):
        regions.methylation_cpg_regions_summary(tmp_path, "both")


def test_a_cpg_is_a_c_followed_by_a_g():
    sequence = numpy.frombuffer(b"CGACCGGCTGC", dtype=numpy.uint8)  # the last C has no base after it
    assert mcr.cpg_positions(sequence).tolist() == [0, 4]
    assert mcr.cpg_positions(numpy.frombuffer(b"C", dtype=numpy.uint8)).tolist() == []
    assert mcr.cpg_positions(numpy.frombuffer(b"", dtype=numpy.uint8)).tolist() == []
    assert mcr.cpg_positions(genome("22")).tolist() == [2, 9, 15, 20, 33, 38]


def test_a_position_gets_the_region_of_its_block():
    starts, codes = mcr.block_starts({"a": [Block(0, 3), Block(7, 9)], "b": [Block(3, 7, -1)], "c": []}, 9)
    assert starts.tolist() == [0, 3, 7]
    found = mcr.region_codes(numpy.arange(9), starts, codes)
    assert found.tolist() == [0, 0, 0, 1, 1, 1, 1, 0, 0]


@pytest.mark.parametrize(
    "blocks",
    [
        {"a": [Block(0, 3)], "b": [Block(4, 9)]},  # position 3 in no block
        {"a": [Block(0, 4)], "b": [Block(3, 9)]},  # position 3 in two
        {"a": [Block(1, 9)]},  # does not begin at 0
        {"a": [Block(0, 8)]},  # ends before the chromosome
        {"a": [Block(0, 10)]},  # ends after it
        {"a": [Block(0, 9), Block(9, 9)]},  # an empty block
        {"a": []},
    ],
)
def test_blocks_that_do_not_divide_the_chromosome_are_refused(blocks):
    with pytest.raises(ValueError):
        mcr.block_starts(blocks, 9)


def test_every_cpg_has_its_regions_and_its_values(tmp_path):
    write_table(tmp_path)
    path, summary = annotate(tmp_path)
    assert path == regions.methylation_cpg_regions(tmp_path, "a")
    assert summary == regions.methylation_cpg_regions_summary(tmp_path, "a")  # beside the table, in the data store
    assert summary.parent == path.parent == regions.methylation_dir(tmp_path)
    assert path.read_text().splitlines() == [
        "chromosome,position,region,region_g,in_methylation_table,samples_with_reads,min_reads,reads,methylation",
        "22,2,cds,cds,1,10,2,42,0.6883333333333332",
        "22,9,cds,introns,1,7,0,24,0.5",  # a region ends between the C and the G
        "22,15,introns,introns,0,,,,",  # the methylation table does not list it
        "22,20,distalIG,distalIG,1,0,0,0,",  # listed without reads: no value
        "22,33,intergenic_RNA,intergenic_RNA,0,,,,",
        "22,38,intergenic_RNA,intergenic_RNA,1,10,5,80,1.0",  # the last two bases of the chromosome
        "X,4,utr3,utr3,0,,,,",  # a chromosome the methylation table has no site on
    ]


def test_the_rows_are_the_cpgs_of_the_genome_in_order(tmp_path):
    write_table(tmp_path)
    table = pandas.read_csv(annotate(tmp_path)[0], **NAMES)
    for chrm, rows in table.groupby("chromosome"):
        sequence = SEQUENCES[chrm]
        assert rows["position"].tolist() == [i for i in range(len(sequence) - 1) if sequence[i : i + 2] == b"CG"]
    assert table["chromosome"].tolist() == ["22"] * 6 + ["X"]
    assert set(table["region"]) | set(table["region_g"]) <= set(triplet_coords.REGIONS)


def test_values_are_copied_to_the_last_digit(tmp_path):
    """Long decimals: the text of the four columns is the same as in the methylation table."""
    values = numpy.random.default_rng(11).random(3000)
    sequence = b"CGA" * len(values)
    sites = {("22", 3 * i): (10, 1, 50 + i, repr(float(value))) for i, value in enumerate(values)}
    write_table(tmp_path, sites)
    path, _ = annotate(
        tmp_path,
        genome=lambda name: numpy.frombuffer(sequence if name == "22" else b"AAAA", dtype=numpy.uint8),
        blocks_of=lambda name, length: {"other": [Block(0, length)]},
    )
    written = [line.split(",", 5)[5] for line in path.read_text().splitlines()[1:]]
    assert written == [f"{n},{fewest},{reads},{level}" for n, fewest, reads, level in sites.values()]


def test_summary_counts_the_cpgs_of_every_region(tmp_path):
    write_table(tmp_path)
    summary = pandas.read_csv(annotate(tmp_path)[1], **NAMES)
    assert list(summary.columns) == list(mcr.SUMMARY_COLUMNS)
    assert summary["chromosome"].drop_duplicates().tolist() == [*regions.CHROMOSOMES, "all"]
    for _, rows in summary.groupby("chromosome"):
        assert rows["region"].tolist() == list(triplet_coords.REGIONS)  # a region without a CpG has a row too
    counts = summary.set_index(["chromosome", "region"])
    assert counts.loc[("22", "cds")].tolist() == [2, 2, 2, 1]
    assert counts.loc[("22", "introns")].tolist() == [1, 0, 0, 0]
    assert counts.loc[("22", "distalIG")].tolist() == [1, 1, 0, 0]
    assert counts.loc[("22", "intergenic_RNA")].tolist() == [2, 1, 1, 0]
    assert counts.loc[("X", "utr3")].tolist() == [1, 0, 0, 0]
    assert counts.loc[("1", "other")].tolist() == [0, 0, 0, 0]
    assert counts.loc[("all", "cds")].tolist() == [2, 2, 2, 1]
    assert counts.loc[("all", "utr3")].tolist() == [1, 0, 0, 0]
    total = summary[summary["chromosome"] == "all"]
    assert total[list(mcr.SUMMARY_COLUMNS[2:])].sum().tolist() == [7, 4, 3, 1]


def test_report_gives_the_counts(tmp_path):
    write_table(tmp_path)
    lines = []
    annotate(tmp_path, report=lines.append)
    assert lines[0] == "4 sites in methylation_CpGsites_a_GRCh38.csv"
    assert "chromosome 22: 6 CpGs, 4 in the methylation table, 3 with a value, 1 with the G in another region" in lines
    assert lines[-1] == "all: 7 CpGs, 4 in the methylation table, 3 with a value, 1 with the G in another region"


@pytest.mark.parametrize("position", [3, 14, 39, 40, 500])  # a G, an A, the last base, past the end
def test_a_site_that_is_not_cg_in_the_genome_stops_the_run(tmp_path, position):
    write_table(tmp_path, dict(sorted({**SITES, ("22", position): (10, 1, 20, "0.5")}.items())))
    with pytest.raises(ValueError, match=f"1 of the 5 sites of chromosome 22 are not CG .* position {position}"):
        annotate(tmp_path)
    assert not regions.methylation_cpg_regions(tmp_path, "a").exists()
    assert not regions.methylation_cpg_regions_summary(tmp_path, "a").exists()
    assert not list(tmp_path.rglob("*.partial"))


def test_a_site_listed_twice_or_out_of_order_stops_the_run(tmp_path):
    path = write_table(tmp_path)
    path.write_text(path.read_text() + "22,38,22,1038,+,10,5,80,1.0\n")
    with pytest.raises(ValueError, match="listed twice"):
        annotate(tmp_path)
    write_table(tmp_path, {("22", 9): SITES["22", 9], ("22", 2): SITES["22", 2]})
    with pytest.raises(ValueError, match="not in increasing order"):
        annotate(tmp_path)
    assert not list(tmp_path.rglob("CpGs_GRCh38*"))


def test_a_site_on_another_sequence_stops_the_run(tmp_path):
    write_table(tmp_path, {**SITES, ("MT", 5): (10, 1, 20, "0.5")})
    with pytest.raises(ValueError, match="lists sites on MT"):
        annotate(tmp_path)


def test_an_earlier_table_stays_when_the_run_stops(tmp_path):
    write_table(tmp_path)
    path, summary = annotate(tmp_path)
    before = path.read_text(), summary.read_text()
    write_table(tmp_path, {**SITES, ("X", 0): (10, 1, 20, "0.5")})  # 22 is written to the partial file, then X stops the run
    with pytest.raises(ValueError, match="chromosome X are not CG"):
        annotate(tmp_path)
    assert (path.read_text(), summary.read_text()) == before
    assert not list(tmp_path.rglob("*.partial"))


def test_the_other_groups_of_samples_have_their_own_table(tmp_path):
    write_table(tmp_path, {("22", 2): (20, 1, 99, "0.25")}, samples="ab")
    with pytest.raises(FileNotFoundError, match="methylation_CpGsites_a_GRCh38.csv"):
        annotate(tmp_path)
    path, summary = annotate(tmp_path, samples="ab")
    assert path.name == "CpGs_GRCh38_regions_methylation_ab.csv" and summary.name == "CpGs_GRCh38_regions_methylation_ab_summary.csv"
    assert path.read_text().splitlines()[1] == "22,2,cds,cds,1,20,1,99,0.25"


def test_a_trial_on_some_chromosomes_writes_elsewhere(tmp_path):
    write_table(tmp_path)
    with pytest.raises(ValueError, match="needs out_dir"):
        annotate(tmp_path, chromosomes=["22"])
    with pytest.raises(ValueError, match="chromosomes must be among"):
        annotate(tmp_path, chromosomes=["23"], out_dir=tmp_path / "trial")
    path, summary = annotate(tmp_path, chromosomes=["X", "22"], out_dir=tmp_path / "trial")  # written in the order 22, X
    assert (path, summary) == (
        tmp_path / "trial" / "CpGs_GRCh38_regions_methylation_a.csv",
        tmp_path / "trial" / "CpGs_GRCh38_regions_methylation_a_summary.csv",
    )
    assert not regions.methylation_cpg_regions(tmp_path, "a").exists()
    assert not regions.methylation_cpg_regions_summary(tmp_path, "a").exists()
    table = pandas.read_csv(path, **NAMES)
    assert table["chromosome"].tolist() == ["22"] * 6 + ["X"]
    assert pandas.read_csv(summary, **NAMES)["chromosome"].drop_duplicates().tolist() == ["22", "X", "all"]
    # the sites of the other chromosomes are left out of a trial, not refused
    only_x = annotate(tmp_path, chromosomes=["X"], out_dir=tmp_path / "trial_x")[0]
    assert only_x.read_text().splitlines()[1:] == ["X,4,utr3,utr3,0,,,,"]


def test_table_does_not_depend_on_how_many_rows_are_read_at_a_time(tmp_path, monkeypatch):
    write_table(tmp_path)
    whole = annotate(tmp_path)[0].read_text()
    monkeypatch.setattr(mcr, "ROWS_AT_A_TIME", 3)  # chromosome 22 comes in two pieces
    assert annotate(tmp_path)[0].read_text() == whole


def test_a_table_without_a_value_column_is_refused(tmp_path):
    path = write_table(tmp_path)
    path.write_text(path.read_text().replace("min_reads", "fewest_reads"))
    with pytest.raises(ValueError, match="has no column min_reads"):
        annotate(tmp_path)


def test_blocks_come_from_triplet_coords_with_the_lists_of_the_data_root(tmp_path, monkeypatch):
    calls = []
    monkeypatch.setattr(triplet_coords, "open_install", lambda install: (calls.append(install), "annot")[1:] + ("homo_sapiens", None))
    monkeypatch.setattr(triplet_coords, "chromosome_blocks", lambda *given: calls.append(given) or "blocks")
    assert mcr.open_blocks(tmp_path)(22, 500) == "blocks"
    assert calls == [tmp_path / "install", ("annot", "22", 500, tmp_path)]


def test_regions_of_real_blocks(tmp_path):
    """Blocks as ``triplet_coords.check_blocks`` accepts them: stranded pieces of one region that touch stay separate blocks."""
    blocks = {region: [] for region in triplet_coords.REGIONS}
    blocks.update({"utr5": [Block(0, 4, 1), Block(4, 6, 0), Block(6, 8, -1)], "cds": [Block(8, 20, -1)], "other": [Block(20, 40, 1)]})
    triplet_coords.check_blocks(blocks, 40)
    table = mcr.chromosome_table("22", genome("22"), blocks, None)
    assert table["region"].astype(str).tolist() == ["utr5", "cds", "cds", "other", "other", "other"]
    assert table["region_g"].astype(str).tolist() == ["utr5", "cds", "cds", "other", "other", "other"]
    assert table["in_methylation_table"].tolist() == [0] * 6 and table["methylation"].isna().all()


def test_cli_writes_the_table_and_its_summary(tmp_path, monkeypatch):
    write_table(tmp_path)
    monkeypatch.setattr(mcr.methylation_liftover, "open_grch38", lambda data_root: genome)
    monkeypatch.setattr(mcr, "open_blocks", lambda data_root: blocks_of)
    runner = CliRunner()
    result = runner.invoke(main, ["methylation-cpg-regions", "--data-root", str(tmp_path)])
    assert result.exit_code == 0, result.output
    assert "all: 7 CpGs, 4 in the methylation table, 3 with a value, 1 with the G in another region" in result.output
    assert len(pandas.read_csv(regions.methylation_cpg_regions(tmp_path, "a"))) == 7
    assert regions.methylation_cpg_regions_summary(tmp_path, "a").is_file()
    assert sorted(path.name for path in tmp_path.iterdir()) == ["methylation_coordinates"]  # nothing outside the methylation folder

    trial = runner.invoke(
        main,
        ["methylation-cpg-regions", "--data-root", str(tmp_path), "--chrm", "22", "--out-dir", str(tmp_path / "trial")],
    )
    assert trial.exit_code == 0, trial.output
    assert len(pandas.read_csv(tmp_path / "trial" / "CpGs_GRCh38_regions_methylation_a.csv")) == 6

    refused = runner.invoke(main, ["methylation-cpg-regions", "--data-root", str(tmp_path), "--chrm", "22"])
    assert refused.exit_code != 0 and "needs out_dir" in str(refused.exception)
    assert runner.invoke(main, ["methylation-cpg-regions", "--data-root", str(tmp_path), "--samples", "both"]).exit_code == 2
