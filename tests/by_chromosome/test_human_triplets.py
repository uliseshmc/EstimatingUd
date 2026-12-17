"""Tests of the per-region sums and of the ``ud human-triplets`` stage (synthetic install)."""

import collections
import csv
import random

import pytest
from click.testing import CliRunner

from estimating_ud import regions
from estimating_ud import triplet_coords as tc
from estimating_ud import triplet_counts as tn
from estimating_ud.by_chromosome import human_triplets

from tests.triplet_coords.test_triplet_coords import DISTANCE, EXPECTED, GENES, LENGTH, RNA, install, repeats_of

B = tc.Block


def made_up_sequence(seed=5):
    """8,000 random bases with N in a distal block, across a cds | intron boundary and at the end."""
    rng = random.Random(seed)
    letters = [rng.choice("ACGT") for _ in range(LENGTH)]
    for start, stop in ((100, 400), (1195, 1203), (7990, 8000)):
        letters[start:stop] = "N" * (stop - start)
    return "".join(letters)


def by_hand(sequence, blocks):
    """(pieces, bases, trinucleotide counts) of some blocks from the letters themselves."""
    table = collections.Counter()
    n_blocks = length = 0
    for block in blocks:
        letters = sequence[block.start:block.stop]
        if block.strand == -1:
            letters = letters[::-1].translate(str.maketrans("ACGT", "TGCA"))
        for piece in filter(None, letters.split("N")):
            n_blocks += 1
            length += len(piece)
            table.update(piece[i:i + 3] for i in range(len(piece) - 2))
    return n_blocks, length, dict(table)


# ---- adding up the blocks of a region


def test_count_region_adds_tables_lengths_and_blocks():
    #           0123456789012345
    sequence = "ACGTACGNNTTTAACG"
    codes = tn.encode(sequence)
    count = tn.count_region(codes, [B(0, 4), B(4, 12), B(13, 16, -1)])
    # ACGT -> ACG CGT; ACG | N N | TTT -> ACG, TTT; the reverse complement of ACG (13-16) is CGT
    assert (count.n_blocks, count.length, count.n_triplets) == (4, 13, 5)
    assert tn.table_as_dict(count.table) == {"ACG": 2, "CGT": 2, "TTT": 1}
    empty = tn.count_region(codes, [])
    assert (empty.n_blocks, empty.length, empty.n_triplets) == (0, 0, 0)
    only_unknown = tn.count_region(codes, [B(7, 9)])
    assert (only_unknown.n_blocks, only_unknown.length, only_unknown.n_triplets) == (0, 0, 0)


def test_count_chromosome_matches_the_letters():
    sequence = made_up_sequence()
    blocks = tc.build_blocks(GENES, LENGTH, repeats_of(), RNA, DISTANCE)
    counts = tn.count_chromosome(tn.encode(sequence), blocks)
    assert tuple(counts) == tc.REGIONS
    for region, count in counts.items():
        assert (count.n_blocks, count.length, tn.table_as_dict(count.table)) == by_hand(sequence, EXPECTED[region]), region
    assert sum(count.length for count in counts.values()) == LENGTH - sequence.count("N")
    # N 100-400 cuts the distal block 0-700 in two; N 1195-1203 shortens a cds and an intron block
    assert counts["distalIG"].n_blocks == len(EXPECTED["distalIG"]) + 1
    assert counts["cds"].length == 1500 - 5 and counts["intronsAR"].length == 50 - 3
    # two windows fewer than bases in every block of three bases or more
    assert counts["cds"].n_triplets == counts["cds"].length - 2 * counts["cds"].n_blocks


def test_count_chromosome_refuses_blocks_that_miss_or_repeat_bases():
    sequence = made_up_sequence()
    codes = tn.encode(sequence)
    blocks = tc.build_blocks(GENES, LENGTH, repeats_of(), RNA, DISTANCE)
    missing = {**blocks, "other": blocks["other"][:-1]}  # 7350-7400 left out; 318 of the 8,000 positions are N
    with pytest.raises(RuntimeError, match="the regions hold 7632 bases, the chromosome 7682"):
        tn.count_chromosome(codes, missing)
    twice = {**blocks, "other": [*blocks["other"], B(6850, 6900, 0)]}  # the strand-0 cds block a second time
    with pytest.raises(RuntimeError, match="the regions hold 7732 bases"):
        tn.count_chromosome(codes, twice)


# ---- the stage


def fake_install(monkeypatch, tmp_path, sequence):
    annot = install(tmp_path)
    blocks_of = tc.chromosome_blocks  # the stage uses the default distance; the worked chromosome uses 300
    monkeypatch.setattr(tc, "chromosome_blocks",
                        lambda annot, seqid, length, list_dir: blocks_of(annot, seqid, length, list_dir, DISTANCE))
    monkeypatch.setattr(tc, "open_install", lambda path: (annot, "homo_sapiens", None))
    monkeypatch.setattr(tn, "open_sequences", lambda config, genome_name: lambda seqid: tn.encode(sequence))


def read_table(path):
    with open(path, newline="") as handle:
        return list(csv.reader(handle))


def test_path_helper(tmp_path):
    assert regions.human_triplets_csv(tmp_path, "X") == tmp_path / "human_triplets" / "chrmX.csv"


def test_run_writes_one_row_per_region(tmp_path, monkeypatch):
    sequence = made_up_sequence()
    fake_install(monkeypatch, tmp_path, sequence)
    path = human_triplets.run("22", tmp_path)
    assert path == tmp_path / "human_triplets" / "chrm22.csv"
    header, *rows = read_table(path)
    assert header[:5] == ["Region", "Chromosome", "n_blocks", "length", "n_triplets"]
    assert header[5:] == list(tn.TRINUCLEOTIDES) and len(header) == 69
    assert [row[0] for row in rows] == list(tc.REGIONS)
    assert {row[1] for row in rows} == {"22"}
    total_length = 0
    for row in rows:
        n_blocks, length, table = by_hand(sequence, EXPECTED[row[0]])
        assert (int(row[2]), int(row[3])) == (n_blocks, length), row[0]
        assert {name: int(n) for name, n in zip(header[5:], row[5:]) if int(n)} == table, row[0]
        assert int(row[4]) == sum(table.values()) == sum(int(n) for n in row[5:])
        total_length += length
    assert total_length == LENGTH - sequence.count("N")


def test_run_refuses_a_sequence_that_does_not_fit_the_blocks(tmp_path, monkeypatch):
    fake_install(monkeypatch, tmp_path, made_up_sequence()[:6000])  # shorter than the annotated genes
    with pytest.raises((ValueError, RuntimeError)):
        human_triplets.run("22", tmp_path)
    assert not (tmp_path / "human_triplets").exists()


def test_cli_writes_the_table(tmp_path, monkeypatch):
    from estimating_ud.cli import main

    fake_install(monkeypatch, tmp_path, made_up_sequence())
    result = CliRunner().invoke(main, ["human-triplets", "--chrm", "22", "--data-root", str(tmp_path)])
    assert result.exit_code == 0, result.output
    path = tmp_path / "human_triplets" / "chrm22.csv"
    assert result.output.strip() == str(path)
    assert len(read_table(path)) == 1 + len(tc.REGIONS)
    result = CliRunner().invoke(main, ["human-triplets", "--chrm", "23", "--data-root", str(tmp_path)])
    assert result.exit_code == 2 and "Invalid value" in result.output
