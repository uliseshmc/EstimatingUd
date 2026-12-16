"""Tests of the trinucleotide table of one block (short made-up sequences, counts worked by hand)."""

import collections
import random

import numpy
import pytest

from estimating_ud import genic_coords as gc
from estimating_ud import triplet_coords as tc
from estimating_ud import triplet_counts as tn

from .test_triplet_coords import DISTANCE, GENES, LENGTH, NO_RNA, RNA, repeats_of

B = tc.Block


def table(sequence, block):
    counts, length = tn.count_block(tn.encode(sequence), block)
    assert counts.shape == (64,) and counts.sum() == max(length - 2, 0)
    return tn.table_as_dict(counts), length


def by_hand(sequence, block):
    """The same table from the letters themselves, without codes."""
    letters = sequence[block.start:block.stop]
    if block.strand == -1:
        letters = letters[::-1].translate(str.maketrans("ACGT", "TGCA"))
    return dict(collections.Counter(letters[i:i + 3] for i in range(len(letters) - 2))), len(letters)


def test_trinucleotide_order_and_codes():
    assert len(tn.TRINUCLEOTIDES) == len(set(tn.TRINUCLEOTIDES)) == 64
    assert tn.TRINUCLEOTIDES[0] == "AAA" and tn.TRINUCLEOTIDES[6] == "ACG" and tn.TRINUCLEOTIDES[-1] == "TTT"
    assert tn.encode("ACGTNacgt?-").tolist() == [0, 1, 2, 3, 4, 4, 4, 4, 4, 4, 4]  # lower case is not a base
    assert tn.encode(b"TGCA").tolist() == [3, 2, 1, 0]


def test_blocks_of_length_one_two_and_three():
    assert table("ACGTT", B(0, 1)) == ({}, 1)
    assert table("ACGTT", B(0, 2)) == ({}, 2)
    assert table("ACGTT", B(0, 3)) == ({"ACG": 1}, 3)


def test_the_window_moves_one_base_at_a_time():
    # AAAAC: AAA at 0 and at 1, AAC at 2
    assert table("AAAAC", B(0, 5)) == ({"AAA": 2, "AAC": 1}, 5)
    assert table("ACGACGACG", B(0, 9)) == ({"ACG": 3, "CGA": 2, "GAC": 2}, 9)


def test_block_at_each_end_of_the_chromosome():
    assert table("CATGGA", B(0, 3)) == ({"CAT": 1}, 3)
    assert table("CATGGA", B(3, 6)) == ({"GGA": 1}, 3)
    codes = tn.encode("CATGGA")
    for bad in (B(3, 7), B(-1, 3), B(6, 6), B(4, 2)):
        with pytest.raises(ValueError, match="empty or outside"):
            tn.count_block(codes, bad)
        with pytest.raises(ValueError, match="empty or outside"):
            tn.split_at_unknown(codes, bad)


def test_two_blocks_side_by_side_share_no_window():
    # ACG|TAC: CGT and GTA cross the boundary and are in neither block
    assert table("ACGTAC", B(0, 3)) == ({"ACG": 1}, 3)
    assert table("ACGTAC", B(3, 6)) == ({"TAC": 1}, 3)
    assert table("ACGTAC", B(0, 6)) == ({"ACG": 1, "CGT": 1, "GTA": 1, "TAC": 1}, 6)


def test_block_next_to_unknown_bases_is_cut():
    sequence = "ACGNNTTTAN"
    codes = tn.encode(sequence)
    assert tn.split_at_unknown(codes, B(0, 10, -1)) == [B(0, 3, -1), B(5, 9, -1)]  # the strand is kept
    assert tn.split_at_unknown(codes, B(0, 3)) == [B(0, 3)]
    assert tn.split_at_unknown(codes, B(2, 6)) == [B(2, 3), B(5, 6)]
    assert tn.split_at_unknown(codes, B(3, 5)) == []  # nothing but N
    assert table(sequence, B(0, 3)) == ({"ACG": 1}, 3)
    assert table(sequence, B(5, 9)) == ({"TTT": 1, "TTA": 1}, 4)  # CGN, GNN, NNT, NTT, TAN are not counted
    with pytest.raises(ValueError, match="not A, C, G or T"):
        tn.count_block(codes, B(0, 10))


def test_minus_strand_block_is_read_in_the_direction_of_its_gene():
    # the reverse complement of AACGT is ACGTT
    assert table("AACGT", B(0, 5, -1)) == ({"ACG": 1, "CGT": 1, "GTT": 1}, 5)
    assert table("AACGT", B(0, 5, 1)) == ({"AAC": 1, "ACG": 1, "CGT": 1}, 5)
    assert table("AACGT", B(0, 2, -1)) == ({}, 2)


def test_strand_zero_block_is_read_on_the_plus_strand():
    assert table("AACGT", B(0, 5, 0)) == table("AACGT", B(0, 5, 1)) == ({"AAC": 1, "ACG": 1, "CGT": 1}, 5)
    with pytest.raises(ValueError, match="strand must be"):
        tn.count_block(tn.encode("AACGT"), B(0, 5, 2))


def test_intron_of_a_minus_strand_gene_is_not_reversed():
    # one minus-strand gene: exons 0-6 and 12-18, both coding, the intron between them
    sequence = "ATGAAA" + "CCGTAG" + "GGATCC" + "ACACACGTGTGT"
    gene = gc.Gene("M", "22", 0, 18, -1, ((0, 6), (12, 18)), ((0, 6), (12, 18)))
    blocks = tc.build_blocks([gene], len(sequence), dict.fromkeys(tc.MASK_LISTS, []), NO_RNA, 3)
    assert blocks["cds"] == [B(0, 6, -1), B(12, 18, -1)] and blocks["introns"] == [B(6, 12, 1)]
    assert table(sequence, blocks["introns"][0]) == ({"CCG": 1, "CGT": 1, "GTA": 1, "TAG": 1}, 6)  # as stored
    assert table(sequence, blocks["cds"][0]) == ({"TTT": 1, "TTC": 1, "TCA": 1, "CAT": 1}, 6)  # TTTCAT


def test_every_base_of_a_chromosome_is_counted_once():
    """The chromosome of test_triplet_coords with a made-up sequence: no position is left out or counted twice."""
    rng = random.Random(3)
    letters = [rng.choice("ACGT") for _ in range(LENGTH)]
    for start, stop in ((100, 400), (1195, 1203), (6860, 6861), (7990, 8000)):  # N in distal, cds | intron, strand 0, the end
        letters[start:stop] = "N" * (stop - start)
    sequence = "".join(letters)
    codes = tn.encode(sequence)
    blocks = tc.build_blocks(GENES, LENGTH, repeats_of(), RNA, DISTANCE)

    times_counted = numpy.zeros(LENGTH, dtype=int)
    windows = strand_zero = 0
    for region, region_blocks in blocks.items():
        for block in region_blocks:
            for piece in tn.split_at_unknown(codes, block):
                counts, length = tn.count_block(codes, piece)
                assert (tn.table_as_dict(counts), length) == by_hand(sequence, piece), (region, piece)
                times_counted[piece.start:piece.stop] += 1
                windows += int(counts.sum())
                strand_zero += piece.strand == 0
    known = numpy.array([letter != "N" for letter in sequence])
    assert (times_counted[known] == 1).all() and (times_counted[~known] == 0).all()
    assert strand_zero == 2  # the strand-0 cds block 6850-6900, cut in two by the N at 6860
    assert windows < int(known.sum())  # two windows fewer per piece

    # the strand-0 stretch is in one block only, read on the plus strand
    holders = [(region, block) for region, region_blocks in blocks.items() for block in region_blocks
               if block.start < 6900 and block.stop > 6850]
    assert holders == [("cds", B(6850, 6900, 0))]
    first, second = tn.split_at_unknown(codes, B(6850, 6900, 0))
    assert (first, second) == (B(6850, 6860, 0), B(6861, 6900, 0))
    assert table(sequence, second) == by_hand(sequence, B(6861, 6900, 1))


def test_sequences_come_from_the_store_opened_read_only(tmp_path, monkeypatch):
    h5seqs = pytest.importorskip("cogent3_h5seqs")
    eti_genome = pytest.importorskip("ensembl_tui._genome")
    calls = []

    class Store:
        def get_seq_bytes(self, seqid):
            return {"22": b"NACGTN"}[seqid]

    class Config:
        def installed_genome(self, species):
            return tmp_path / species

    def load(path, mode="unset", **kwargs):
        calls.append((path, mode))
        return Store()

    monkeypatch.setattr(h5seqs, "load_seqs_data_unaligned", load)
    sequence_of = tn.open_sequences(Config(), "homo_sapiens")
    assert sequence_of(22).tolist() == [4, 0, 1, 2, 3, 4]
    assert calls == [(tmp_path / "homo_sapiens" / eti_genome.SEQ_STORE_NAME, "r")]
