"""Tests of ``ud regions-bed``: the BED file of every region (synthetic install, and made-up regions)."""

import pytest
from click.testing import CliRunner

from estimating_ud import regions
from estimating_ud import triplet_coords as tc
from estimating_ud import triplet_counts as tn
from estimating_ud.by_chromosome import human_triplets
from estimating_ud.stages import regions_bed

from tests.by_chromosome.test_human_triplets import by_hand, fake_install, made_up_sequence
from .test_triplet_coords import EXPECTED, LENGTH

B = tc.Block
QUIET = {"report": lambda line: None}


def read_bed(path):
    return [tuple(line.split("\t")) for line in path.read_text().splitlines()]


def rows_of(path, chrm):
    return [(int(start), int(stop)) for name, start, stop in read_bed(path) if name == chrm]


# ---- made-up regions: every chromosome is 40 bases, all ``other`` unless said here

#               0         1         2         3
#               0123456789012345678901234567890123456789
SEQUENCE_22 = "ACGTACGTACNNNNACGTACGTACGTACGTACGTACGTAC"
BLOCKS = {
    # cds: two blocks of genes on different strands touch at 6; N at 10-14 cuts the introns block
    "22": {"cds": [B(0, 6, 1), B(6, 8, -1)], "introns": [B(8, 20)], "distalIG": [B(20, 30)], "other": [B(30, 40)]},
    "2": {"utr5": [B(0, 4, -1)], "other": [B(4, 40)]},
}
SEQUENCES = {"22": SEQUENCE_22}


def genome(name):
    return tn.encode(SEQUENCES.get(str(name), "ACGT" * 10))


def blocks_of(name, length):
    given = BLOCKS.get(str(name), {"other": [B(0, length)]})
    return {region: given.get(region, []) for region in tc.REGIONS}


def write(data_root, **kwargs):
    return regions_bed.run(data_root, **{**QUIET, "genome": genome, "blocks_of": blocks_of, **kwargs})


def test_paths(tmp_path):
    folder = tmp_path / "annotations_coordinates" / "genomic_regions"
    assert regions.genomic_regions_bed_dir(tmp_path) == folder
    assert regions.genomic_region_bed(tmp_path, "intergenic_RNA") == folder / "intergenic_RNA.bed"


def test_bed_intervals_joins_pieces_that_touch_and_refuses_pieces_that_overlap():
    assert regions_bed.bed_intervals([B(0, 6, 1), B(6, 8, -1), B(9, 12, 0)]) == [(0, 8), (9, 12)]
    assert regions_bed.bed_intervals([]) == []
    with pytest.raises(RuntimeError, match="hold 9 bases and cover 8 positions"):
        regions_bed.bed_intervals([B(0, 6, 1), B(5, 8, -1)])


def test_run_writes_one_file_per_region_for_every_chromosome(tmp_path):
    lines = []
    paths = write(tmp_path, report=lines.append)
    folder = tmp_path / "annotations_coordinates" / "genomic_regions"
    assert paths == [folder / f"{region}.bed" for region in tc.REGIONS]
    assert sorted(path.name for path in folder.iterdir()) == sorted(f"{region}.bed" for region in tc.REGIONS)
    # three columns, no header, no strand: the two cds blocks that touch are one row
    assert (folder / "cds.bed").read_text() == "22\t0\t8\n"
    # the N at 10-14 are in no region
    assert read_bed(folder / "introns.bed") == [("22", "8", "10"), ("22", "14", "20")]
    assert read_bed(folder / "distalIG.bed") == [("22", "20", "30")]
    assert read_bed(folder / "utr5.bed") == [("2", "0", "4")]
    assert (folder / "intergenicAR.bed").read_text() == ""
    # the chromosomes follow one another in the order of their names as text
    other = read_bed(folder / "other.bed")
    assert [name for name, _, _ in other] == sorted(regions.CHROMOSOMES)
    assert other[:3] == [("1", "0", "40"), ("10", "0", "40"), ("11", "0", "40")]
    assert ("2", "4", "40") in other and ("22", "30", "40") in other
    # the eleven files hold every A, C, G and T once
    bases = sum(int(stop) - int(start) for path in paths for _, start, stop in read_bed(path))
    assert bases == 24 * 40 - 4
    assert "chromosome 22: 5 rows, 36 bases; no count table to compare with" in lines
    assert "introns.bed: 2 rows, 8 bases" in lines and lines[-1] == "all: 29 rows, 956 bases"


def test_run_on_some_chromosomes_needs_another_folder(tmp_path):
    with pytest.raises(ValueError, match="needs out_dir"):
        write(tmp_path, chromosomes=["22"])
    with pytest.raises(ValueError, match="chromosomes must be among"):
        write(tmp_path, chromosomes=["23"], out_dir=tmp_path / "trial")
    paths = write(tmp_path, chromosomes=["22", "2", "22"], out_dir=tmp_path / "trial")
    assert {path.parent for path in paths} == {tmp_path / "trial"}
    assert read_bed(tmp_path / "trial" / "other.bed") == [("2", "4", "40"), ("22", "30", "40")]
    assert not (tmp_path / "annotations_coordinates").exists()


@pytest.mark.parametrize(
    ("blocks", "message"),
    [
        ({"cds": [B(0, 8)], "introns": [B(6, 20)], "other": [B(20, 40)]}, "regions share positions"),
        ({"cds": [B(0, 8, 1), B(4, 8, -1)], "other": [B(8, 40)]}, "chromosome 22: the pieces hold 12 bases and cover 8"),
        ({"cds": [B(0, 8)], "other": [B(20, 40)]}, "the regions hold 28 bases, the chromosome 36"),
    ],
)
def test_run_refuses_regions_that_do_not_divide_the_chromosome(tmp_path, blocks, message):
    folder = tmp_path / "annotations_coordinates" / "genomic_regions"
    write(tmp_path)
    before = {path.name: path.read_text() for path in folder.iterdir()}

    def bad(name, length):
        return {region: blocks.get(region, []) for region in tc.REGIONS} if name == "22" else blocks_of(name, length)

    with pytest.raises(RuntimeError, match=message):
        write(tmp_path, blocks_of=bad)
    # the files of the run before are left as they were, and nothing half-written is left
    assert {path.name: path.read_text() for path in folder.iterdir()} == before


def test_run_refuses_regions_that_are_not_the_eleven(tmp_path):
    with pytest.raises(RuntimeError, match="not the eleven of triplet_coords"):
        write(tmp_path, blocks_of=lambda name, length: {"other": [B(0, length)]})


# ---- the synthetic install, and the count table of ud human-triplets


def test_run_writes_the_bases_human_triplets_counted(tmp_path, monkeypatch):
    sequence = made_up_sequence()
    fake_install(monkeypatch, tmp_path, sequence)
    counts = human_triplets.run("22", tmp_path)
    lines = []
    paths = regions_bed.run(tmp_path, chromosomes=["22"], out_dir=tmp_path / "trial", report=lines.append)
    counted = regions_bed.read_counted(counts)
    assert [path.stem for path in paths] == list(tc.REGIONS) == list(counted)
    for path in paths:
        rows = rows_of(path, "22")
        assert len(rows) == len(read_bed(path))  # no row of another chromosome
        assert rows == sorted(rows) and all(stop < start for (_, stop), (start, _) in zip(rows, rows[1:]))
        assert not any("N" in sequence[start:stop] for start, stop in rows)
        n_blocks, length, _ = by_hand(sequence, EXPECTED[path.stem])
        assert sum(stop - start for start, stop in rows) == length == counted[path.stem][1]
        assert len(rows) <= n_blocks == counted[path.stem][0]
    # N 1195-1203 shortens a cds block; the cds blocks of strand 1, 0 and -1 from 6600 to 7300 are one row
    assert rows_of(tmp_path / "trial" / "cds.bed", "22") == [
        (1100, 1195), (1400, 1600), (1800, 1900), (5100, 5200), (5400, 5600), (5800, 5900), (6600, 7300)
    ]
    # N 100-400 cuts the first distal block and N 7990-8000 shortens the last
    assert rows_of(tmp_path / "trial" / "distalIG.bed", "22") == [(0, 100), (400, 700), (2500, 3000), (3900, 4700), (7700, 7990)]
    assert rows_of(tmp_path / "trial" / "intronsAR.bed", "22") == [(1203, 1250)]
    known = LENGTH - sequence.count("N")
    assert sum(stop - start for path in paths for start, stop in rows_of(path, "22")) == known
    assert lines[0].startswith("chromosome 22: ") and lines[0].endswith(f"{known} bases; the pieces and bases of chrm22.csv")


def test_run_refuses_regions_that_are_not_those_of_the_count_table(tmp_path, monkeypatch):
    fake_install(monkeypatch, tmp_path, made_up_sequence())
    counts = human_triplets.run("22", tmp_path)
    text = counts.read_text()
    counted = regions_bed.read_counted(counts)["distalIG"]
    assert counted == (5, 1990)
    counts.write_text(text.replace("distalIG,22,5,1990,", "distalIG,22,5,2300,"))
    with pytest.raises(RuntimeError, match=r"chromosome 22: .*chrm22.csv was counted on.*distalIG \(5, 1990\) here and \(5, 2300\) in the table"):
        regions_bed.run(tmp_path, chromosomes=["22"], out_dir=tmp_path / "trial", **QUIET)
    assert not list((tmp_path / "trial").iterdir())
    # a region the table does not hold
    counts.write_text("".join(line for line in text.splitlines(keepends=True) if not line.startswith("other,")))
    with pytest.raises(RuntimeError, match=r"other \(6, 300\) here and absent in the table"):
        regions_bed.run(tmp_path, chromosomes=["22"], out_dir=tmp_path / "trial", **QUIET)


def test_cli_writes_the_files(tmp_path, monkeypatch):
    from estimating_ud.cli import main

    fake_install(monkeypatch, tmp_path, made_up_sequence())
    trial = tmp_path / "trial"
    result = CliRunner().invoke(main, ["regions-bed", "--chrm", "22", "--out-dir", str(trial), "--data-root", str(tmp_path)])
    assert result.exit_code == 0, result.output
    assert result.output.splitlines()[-len(tc.REGIONS):] == [str(trial / f"{region}.bed") for region in tc.REGIONS]
    assert "no count table to compare with" in result.output
    result = CliRunner().invoke(main, ["regions-bed", "--chrm", "22", "--data-root", str(tmp_path)])
    assert result.exit_code != 0 and "needs out_dir" in str(result.exception)
