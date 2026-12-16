"""The gap-flank filter of the non-cds blocks (``estimating_ud.flank_filter``).

What must be kept is worked out a second way, column by column, in :func:`expected_columns`.
"""

import random

import pytest
from cogent3 import get_app, make_aligned_seqs

from estimating_ud import flank_filter as ff

NAMES = ("Human", "Chimpanzee", "Orangutan")
BASES = "ACGT"


def alignment(human: str, chimp: str | None = None, orang: str | None = None):
    seqs = dict(zip(NAMES, (human, chimp or human, orang or human)))
    aln = make_aligned_seqs(seqs, moltype="dna")
    aln.source = "block.fa"
    return aln


def bases(n: int, seed: int = 0) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice(BASES) for _ in range(n))


def put(seq: str, at: int, text: str) -> str:
    return seq[:at] + text + seq[at + len(text):]


def expected_columns(rows: list[str], motif_length: int, flank: int) -> list[int]:
    """The kept columns, one column at a time: no array, no run arithmetic."""
    length = len(rows[0])
    is_gap = [any(row[i] == "-" for row in rows) for i in range(length)]
    near = [any(is_gap[j] for j in range(max(0, i - flank), min(length, i + flank + 1))) for i in range(length)]
    kept, i = [], 0
    while i < length:
        if near[i]:
            i += 1
            continue
        stop = i
        while stop < length and not near[stop]:
            stop += 1
        for start in range(i, stop - motif_length + 1, motif_length):  # motifs from the first column of the slice
            if all(row[k] in BASES for row in rows for k in range(start, start + motif_length)):
                kept.extend(range(start, start + motif_length))
        i = stop
    return kept


def columns_of(stretches) -> list[int]:
    return [column for start, stop in stretches for column in range(start, stop)]


def kept_text(block, name: str) -> str:
    return str(block.aln.seqs[name])


def test_runs_and_widen():
    mask = [False, True, True, False, False, False, True]
    assert ff.runs(mask) == [(1, 3), (6, 7)]
    assert ff.runs([False] * 3) == [] and ff.runs([]) == []
    assert ff.widen([False] * 4 + [True] + [False] * 4, 2).tolist() == [False, False, True, True, True, True, True, False, False]
    assert ff.widen([True] + [False] * 3, 5).tolist() == [True] * 4  # clipped at the ends
    assert ff.widen(mask, 0).tolist() == mask
    with pytest.raises(ValueError):
        ff.widen(mask, -1)


def test_six_columns_go_on_each_side_of_a_gap_in_one_species():
    human = bases(40)
    aln = alignment(human, orang=put(human, 20, "--"))
    block = ff.filter_block(aln, motif_length=1, flank=6)
    assert block.stretches == [(0, 14), (28, 40)]  # columns 14-19 and 22-27 are the flanks
    assert kept_text(block, "Human") == human[:14] + human[28:]
    assert block.aln.source == "block.fa"
    # trinucleotides are read from the first column of each slice: 14 columns give 4, 12 give 4
    assert ff.filter_block(aln, motif_length=3, flank=6).stretches == [(0, 12), (28, 40)]


def test_a_column_that_is_a_gap_in_all_three_species_is_a_gap():
    human = put(bases(40), 20, "--")
    block = ff.filter_block(alignment(human), motif_length=1, flank=6)
    assert block.stretches == [(0, 14), (28, 40)]


def test_the_flank_is_an_argument():
    human = bases(40)
    aln = alignment(human, chimp=put(human, 20, "--"))
    assert ff.filter_block(aln, 1, flank=0).stretches == [(0, 20), (22, 40)]
    assert ff.filter_block(aln, 1, flank=2).stretches == [(0, 18), (24, 40)]
    assert ff.filter_block(aln, 1, flank=30) is None


def test_a_gap_near_an_end_takes_the_end_and_the_ends_themselves_take_nothing():
    human = bases(40)
    assert ff.filter_block(alignment(human, orang=put(human, 3, "-")), 1, 6).stretches == [(10, 40)]
    assert ff.filter_block(alignment(human, orang=put(human, 37, "-")), 1, 6).stretches == [(0, 31)]
    assert ff.filter_block(alignment(human), 1, 6).stretches == [(0, 40)]  # no gap: the block is whole


def test_two_gaps_close_together_leave_nothing_between():
    human = bases(60)
    twelve_apart = put(put(human, 10, "-"), 22, "-")  # 11 columns between, all in a flank
    assert ff.filter_block(alignment(human, orang=twelve_apart), 1, 6).stretches == [(0, 4), (29, 60)]
    fourteen_apart = put(put(human, 10, "-"), 24, "-")  # column 17 is in neither flank
    assert ff.filter_block(alignment(human, orang=fourteen_apart), 1, 6).stretches == [(0, 4), (17, 18), (31, 60)]
    # one column is no trinucleotide; the last slice starts its own frame at column 31
    assert ff.filter_block(alignment(human, orang=fourteen_apart), 3, 6).stretches == [(0, 3), (31, 58)]


def test_a_masked_base_is_not_a_gap_and_goes_with_its_trinucleotide():
    human = bases(30)
    aln = alignment(put(human, 7, "?"))
    assert ff.filter_block(aln, 1, 6).stretches == [(0, 7), (8, 30)]  # no flank around a ?
    assert ff.filter_block(aln, 3, 6).stretches == [(0, 6), (9, 30)]  # the trinucleotide of columns 6-8 goes
    # any other symbol than A, C, G, T goes the same way
    assert ff.filter_block(alignment(human, chimp=put(human, 7, "N")), 3, 6).stretches == [(0, 6), (9, 30)]


def test_a_masked_base_in_a_flank_counts_as_one_of_its_columns():
    human = bases(40)
    gapped = put(human, 20, "--")
    plain = ff.filter_block(alignment(human, orang=gapped), 1, 6)
    masked = ff.filter_block(alignment(put(human, 16, "??"), orang=gapped), 1, 6)
    assert masked.stretches == plain.stretches == [(0, 14), (28, 40)]  # the flank is not made longer


def test_nothing_survives():
    human = bases(12)
    assert ff.filter_block(alignment(human, orang=put(human, 6, "-")), 1, 6) is None
    assert ff.filter_block(alignment("?" * 12), 1, 6) is None
    assert ff.filter_block(alignment(bases(2)), 3, 6) is None  # shorter than one trinucleotide


def test_without_gaps_it_is_omit_degenerates():
    human = put(put(bases(61, seed=3), 10, "?"), 40, "??")
    aln = alignment(human, chimp=bases(61, seed=4))
    for motif_length in (1, 3):
        plain = get_app("omit_degenerates", moltype="dna", motif_length=motif_length)(aln)
        assert ff.filter_block(aln, motif_length, 6).aln.to_dict() == plain.to_dict()


@pytest.mark.parametrize("motif_length", [1, 3])
@pytest.mark.parametrize("flank", [0, 1, 6])
def test_the_kept_columns_are_those_worked_out_column_by_column(motif_length, flank):
    rng = random.Random(100 * motif_length + flank)
    for _ in range(40):
        length = rng.randrange(1, 160)
        rows = [[rng.choice(BASES) for _ in range(length)] for _ in NAMES]
        for _ in range(rng.randrange(0, 5)):  # gap runs in one, two or three species
            start, size = rng.randrange(length), rng.randrange(1, 6)
            for row in rng.sample(rows, rng.randrange(1, 4)):
                row[start : start + size] = "-" * len(row[start : start + size])
        for _ in range(rng.randrange(0, 4)):  # masked runs and single ambiguity codes
            start, size = rng.randrange(length), rng.randrange(1, 8)
            row = rng.choice(rows)
            row[start : start + size] = rng.choice("?N") * len(row[start : start + size])
        rows = ["".join(row) for row in rows]
        aln = alignment(*rows)
        expected = expected_columns(rows, motif_length, flank)
        assert columns_of(ff.kept_stretches(aln, motif_length, flank)) == expected
        block = ff.filter_block(aln, motif_length, flank)
        if not expected:
            assert block is None
            continue
        assert columns_of(block.stretches) == expected
        for name, row in zip(NAMES, rows):
            assert kept_text(block, name) == "".join(row[i] for i in expected)
        assert len(block.aln) % motif_length == 0


def test_stretches_that_are_not_the_filtered_block_stop_the_filter(monkeypatch):
    human = bases(40)
    aln = alignment(human, orang=put(human, 20, "--"))
    monkeypatch.setattr(ff, "kept_stretches", lambda *args: [(0, 14), (27, 39)])  # same size, one column off
    with pytest.raises(ff.FlankFilterError, match="are not the 26 columns omit_degenerates kept"):
        ff.filter_block(aln, 1, 6)
