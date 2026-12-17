"""Tests of the blocks of the filtered alignments (docs/by_chromosome/human_seqtodo_plan.md, chunk 6).

Everything here is short and made up, with the answer worked out by hand.
"""

import numpy
import pytest

from estimating_ud import blocks_sitesin_trinucmodel as bk
from estimating_ud import genic_coords as gc
from estimating_ud import triplet_counts as tn
from estimating_ud.triplet_coords import Block as B


def revcomp(sequence):
    return sequence[::-1].translate(str.maketrans("ACGT", "TGCA"))


def letters(codes):
    return "".join(tn.BASES[code] for code in codes)


def gene(name, strand, cds):
    return gc.Gene(stable_id=name, seqid="22", start=min(s for s, _ in cds), stop=max(e for _, e in cds),
                   strand=strand, exons=tuple(cds), cds=tuple(cds))


# ---- the block rule

GOOD = "ACGTACGTACGT"  # four triplets


def test_region_vocabulary():
    from estimating_ud import regions

    assert sorted(bk.REGIONS) == sorted(regions.CONSTRAINT_REGIONS) and len(bk.REGIONS) == 9  # the regions with a constraint
    assert bk.REGIONS[0] == "cds" and bk.REGIONS[-1] == "intergenic_RNA"
    assert "intergenicAR" not in bk.REGIONS and "other" not in bk.REGIONS
    assert bk.NAMES == ("Human", "Chimpanzee", "Orangutan")


def test_all_good_is_one_block():
    assert bk.good_triplet_blocks([GOOD, GOOD, GOOD]) == [(0, 12)]
    assert bk.good_triplet_blocks([GOOD.encode(), GOOD.encode(), GOOD.encode()]) == [(0, 12)]


@pytest.mark.parametrize("species", [0, 1, 2])
@pytest.mark.parametrize("character", ["-", "?", "N", "R", "n"])
@pytest.mark.parametrize(
    ("column", "blocks"),
    [
        (0, [(3, 12)]),  # the first triplet is bad
        (4, [(0, 3), (6, 12)]),  # the second: two blocks, the first of one triplet
        (8, [(0, 6), (9, 12)]),
        (11, [(0, 9)]),
    ],
)
def test_one_bad_character_in_any_species_ends_a_block(species, character, column, blocks):
    seqs = [GOOD, GOOD, GOOD]
    seqs[species] = GOOD[:column] + character + GOOD[column + 1:]
    assert bk.good_triplet_blocks(seqs) == blocks


def test_the_frame_starts_at_the_first_column():
    # columns 1-9 are nine good columns in a row, but the triplets are 0-2, 3-5, 6-8: only two are good
    human = "-ACGTACGTA"
    other = "AACGTACGTA"
    assert bk.good_triplet_blocks([human, other, other]) == [(3, 9)]


def test_a_trailing_partial_triplet_is_never_read():
    assert bk.good_triplet_blocks(["ACGTACGT"] * 3) == [(0, 6)]
    assert bk.good_triplet_blocks(["AC"] * 3) == []
    assert bk.good_triplet_blocks([""] * 3) == []


def test_bad_triplets_only():
    assert bk.good_triplet_blocks(["ACGTAC", "A-GTAC", "ACGT?C"]) == []


def test_sequences_of_different_lengths_are_refused():
    with pytest.raises(ValueError, match="different lengths"):
        bk.good_triplet_blocks(["ACGTAC", "ACGTAC", "ACGTA"])


def test_kept_columns():
    assert bk.kept_columns("ACGTACGTACGT", [(0, 3), (6, 12)]) == b"ACG" + b"GTACGT"
    assert bk.kept_columns(b"AC-TAC", []) == b""


# ---- which fragments are used


def test_one_to_one():
    records = [
        ("homo_sapiens:22:10-16:1", b"ACGTAC"),
        ("gorilla_gorilla:22:5-9:1", b"AC--AC"),  # ignored, gaps and all
        ("pongo_abelii:22:30-36:-1", b"ACGTAC"),
        ("pan_troglodytes:22:20-26:1", b"ACGTAT"),
    ]
    found = bk.one_to_one(records, ":")
    assert list(found) == ["Human", "Chimpanzee", "Orangutan"]
    assert found["Human"] == ("homo_sapiens:22:10-16:1", b"ACGTAC")
    assert found["Chimpanzee"][1] == b"ACGTAT"
    # two Human records, a species missing, the separator of the other kind of file
    assert bk.one_to_one([*records, ("homo_sapiens:22:50-56:1", b"ACGTAC")], ":") is None
    assert bk.one_to_one(records[:3], ":") is None
    assert bk.one_to_one(records, "-") is None
    cds = [("homo_sapiens-ENSG1", b"ATG"), ("pan_troglodytes-ENSG2", b"ATG"), ("pongo_abelii-ENSG3", b"ATG")]
    assert bk.one_to_one(cds, "-")["Orangutan"] == ("pongo_abelii-ENSG3", b"ATG")


def test_read_fasta_joins_lines_and_upper_cases(tmp_path):
    path = tmp_path / "x.fa"
    path.write_text(">homo_sapiens:22:0-8:1\nACgt\nAC?-\n>pan_troglodytes:22:0-8:1\nACGTACGT\n")
    assert bk.read_fasta(path) == [("homo_sapiens:22:0-8:1", b"ACGTAC?-"), ("pan_troglodytes:22:0-8:1", b"ACGTACGT")]


# ---- where a block lies on the genome


def test_record_names_and_places():
    record = bk.parse_record_name("homo_sapiens:22:100-112:-1")
    assert record == bk.Record("22", 100, 112, -1)
    assert bk.parse_record_name("homo_sapiens:X:5-9:1") == bk.Record("X", 5, 9, 1)
    for bad in ("homo_sapiens-ENSG1", "pan_troglodytes:22:1-5:1", "homo_sapiens:22:1-5:0"):
        with pytest.raises(bk.BlocksError, match="not a Human record name"):
            bk.parse_record_name(bad)
    # a masked base counts as a base of the genome, a gap does not
    assert list(bk.ungapped_index(b"AC--G?T")) == [0, 1, 2, 2, 2, 3, 4, 5]
    plus = bk.Record("22", 100, 112, 1)
    assert bk.genome_interval(plus, 0, 3) == (100, 103) and bk.genome_interval(plus, 9, 12) == (109, 112)
    # a minus record is written from its last position down
    assert bk.genome_interval(record, 0, 3) == (109, 112) and bk.genome_interval(record, 9, 12) == (100, 103)


def test_strand_map_cuts_where_the_strand_changes():
    strands = bk.StrandMap([B(30, 40, -1), B(10, 20, 1), B(20, 30, 0), B(40, 50, -1), B(60, 70, 1)])
    assert strands.pieces(12, 18) == [B(12, 18, 1)]
    # 30-40 and 40-50 touch and are of one strand: one piece
    assert strands.pieces(15, 45) == [B(15, 20, 1), B(20, 30, 0), B(30, 45, -1)]
    assert strands.pieces(10, 50) == [B(10, 20, 1), B(20, 30, 0), B(30, 50, -1)]
    for start, stop in ((5, 15), (45, 55), (45, 65), (52, 58), (70, 75)):
        with pytest.raises(bk.BlocksError, match="lies in no UTR"):
            strands.pieces(start, stop)


#         0         1         2
#         0123456789012345678901234567
GENOME = "TTGACCATGCATTGCAAGCTAGGTCCAA"


def stretch_of(strand, start, stop, aln_start=0, fragment="f.fa"):
    return bk.Stretch(fragment, strand, start, stop, aln_start, aln_start + stop - start)


def test_stretch_pieces_of_a_plus_record():
    written = tn.encode(GENOME[3:18])
    stretch = stretch_of(1, 3, 18)
    bk.check_on_genome(written, stretch, tn.encode(GENOME))
    pieces = bk.stretch_pieces(written, stretch)
    assert [(interval, letters(codes)) for interval, codes in pieces] == [((3, 18), GENOME[3:18])]


def test_stretch_pieces_of_a_minus_record_are_turned_to_the_plus_strand():
    # the filtered file holds the record as written: the reverse complement of the genome
    written = tn.encode(revcomp(GENOME[3:18]))
    stretch = stretch_of(-1, 3, 18)
    bk.check_on_genome(written, stretch, tn.encode(GENOME))
    pieces = bk.stretch_pieces(written, stretch)
    assert [(interval, letters(codes)) for interval, codes in pieces] == [((3, 18), GENOME[3:18])]
    # counted as written it would give other trinucleotides: the Oman model tells the two strands apart
    as_read, as_written = bk.RegionBlocks(), bk.RegionBlocks()
    as_read.add(pieces)
    as_written.add([((3, 18), written)])
    assert as_read.n_triplets == as_written.n_triplets == 13 and not numpy.array_equal(as_read.table, as_written.table)
    assert tn.table_as_dict(as_read.table)["ACC"] == 1 and "ACC" not in tn.table_as_dict(as_written.table)


@pytest.mark.parametrize("record_strand", [1, -1])
def test_utr_pieces_are_read_in_the_direction_of_their_gene(record_strand):
    # 3-9 belongs to a minus-strand gene, 9-15 to genes of both strands, 15-18 to a plus-strand gene
    strands = bk.StrandMap([B(3, 9, -1), B(9, 15, 0), B(15, 18, 1)])
    written = GENOME[3:18] if record_strand == 1 else revcomp(GENOME[3:18])
    pieces = bk.stretch_pieces(tn.encode(written), stretch_of(record_strand, 3, 18), strands)
    read = {interval: letters(codes) for interval, codes in pieces}
    assert read == {
        (3, 9): revcomp(GENOME[3:9]),  # the direction of the minus-strand gene
        (9, 15): GENOME[9:15],  # strand 0: the plus strand
        (15, 18): GENOME[15:18],
    }
    # one stretch of 15 bases became three pieces: 4 + 4 + 1 windows, not 13
    counts = bk.RegionBlocks()
    counts.add(pieces)
    assert (counts.n_fragments, counts.n_blocks, counts.length, counts.n_triplets) == (1, 3, 15, 9)


def test_a_utr_position_without_a_strand_stops():
    strands = bk.StrandMap([B(3, 9, -1)])
    with pytest.raises(bk.BlocksError, match="position 9 .* lies in no UTR"):
        bk.stretch_pieces(tn.encode(GENOME[3:18]), stretch_of(1, 3, 18), strands)


def test_a_stretch_that_is_not_as_long_as_its_coordinates_say_stops():
    with pytest.raises(bk.BlocksError, match="15 bases is placed at 3-20"):
        bk.stretch_pieces(tn.encode(GENOME[3:18]), bk.Stretch("f.fa", 1, 3, 20, 0, 15))


def test_check_on_genome_refuses_bases_that_are_not_the_genome():
    genome = tn.encode(GENOME)
    # shifted by one position, on either strand
    with pytest.raises(bk.BlocksError, match=r"are not the genome at 4-19 \(strand 1\): they differ at base 0"):
        bk.check_on_genome(tn.encode(GENOME[3:18]), stretch_of(1, 4, 19), genome)
    with pytest.raises(bk.BlocksError, match=r"strand -1"):
        bk.check_on_genome(tn.encode(revcomp(GENOME[3:18])), stretch_of(-1, 4, 19), genome)
    # the right place read on the wrong strand
    with pytest.raises(bk.BlocksError, match="are not the genome"):
        bk.check_on_genome(tn.encode(GENOME[3:18]), stretch_of(-1, 3, 18), genome)
    # one base changed, and a stretch that runs off the chromosome
    changed = GENOME[3:10] + ("A" if GENOME[10] != "A" else "C") + GENOME[11:18]
    with pytest.raises(bk.BlocksError, match="differ at base 7 of the stretch"):
        bk.check_on_genome(tn.encode(changed), stretch_of(1, 3, 18), genome)
    with pytest.raises(bk.BlocksError, match="outside a chromosome of 28 bases"):
        bk.check_on_genome(tn.encode(GENOME[20:28] + "A"), stretch_of(1, 20, 29), genome)


def write_stretches(path, rows, header=bk.STRETCH_COLUMNS):
    path.write_text("".join(",".join(str(x) for x in row) + "\n" for row in [header, *rows]))
    return path


def test_read_stretches(tmp_path):
    rows = [("a.fa", 1, 100, 109, 0, 9), ("a.fa", 1, 120, 126, 9, 15), ("b.fa", -1, 40, 43, 15, 18)]
    path = write_stretches(tmp_path / "s.csv", rows)
    stretches = bk.read_stretches(path, 18)
    assert stretches == [bk.Stretch(*row) for row in rows]
    assert all(isinstance(value, int) for stretch in stretches for value in stretch[1:])
    assert bk.read_stretches(write_stretches(tmp_path / "empty.csv", []), 0) == []


@pytest.mark.parametrize(
    ("rows", "length", "message"),
    [
        # the stretches are not the whole alignment
        ([("a.fa", 1, 100, 109, 0, 9)], 12, "the stretches hold 9 columns, the filtered alignment holds 12"),
        ([("a.fa", 1, 100, 109, 0, 9), ("a.fa", 1, 120, 126, 9, 15)], 9, "hold 15 columns, the filtered alignment holds 9"),
        # they do not follow one another: a hole, an overlap, a table that does not begin at column 0
        ([("a.fa", 1, 100, 109, 0, 9), ("a.fa", 1, 120, 126, 12, 18)], 18, "line 3: the stretch begins at column 12 .* ends at 9"),
        ([("a.fa", 1, 100, 109, 0, 9), ("a.fa", 1, 120, 126, 6, 12)], 12, "line 3: the stretch begins at column 6"),
        ([("a.fa", 1, 100, 109, 3, 12)], 12, "line 2: the stretch begins at column 3"),
        # not whole trinucleotides, or empty
        ([("a.fa", 1, 100, 108, 0, 8)], 8, "a stretch of 8 columns is not a whole number of trinucleotides"),
        ([("a.fa", 1, 100, 100, 0, 0)], 0, "a stretch of 0 columns"),
        # not as long on the genome as in the alignment
        ([("a.fa", 1, 100, 110, 0, 9)], 9, "9 columns are placed on the genome at 100-110"),
        # a Human record that stage 3 could not place: no strand and no coordinates
        ([("a.fa", "", "", "", 0, 9)], 9, "the stretch of a.fa has no coordinates: its Human record could not be placed"),
        ([("a.fa", 0, 100, 109, 0, 9)], 9, "the strand of a Human record is 1 or -1, not 0"),
        ([("a.fa", 1, "x", 109, 0, 9)], 9, "does not hold a strand and five positions"),
        ([("a.fa", 1, 100, 109, 0)], 9, "5 fields, expected 6"),
    ],
)
def test_read_stretches_refuses_a_table_that_is_not_the_alignment(tmp_path, rows, length, message):
    with pytest.raises(bk.BlocksError, match=message):
        bk.read_stretches(write_stretches(tmp_path / "s.csv", rows), length)


def test_read_stretches_refuses_another_table(tmp_path):
    path = write_stretches(tmp_path / "s.csv", [("a.fa", 1, 100, 109, 0, 9)], header=("fragment", "start", "stop"))
    with pytest.raises(bk.BlocksError, match="expected the columns fragment, strand, genome_start"):
        bk.read_stretches(path, 9)


# ---- cds: the exons of a gene


def test_exon_map_of_a_plus_strand_gene():
    g = gene("P", 1, [(15, 21), (3, 9)])  # given out of order: 3-9 comes first
    assert bk.coding_pieces(g) == [(3, 9), (15, 21)]
    assert bk.exon_ends(g) == [6, 12]
    genome = tn.encode(GENOME)
    assert letters(bk.coding_sequence(g, genome)) == GENOME[3:9] + GENOME[15:21]
    assert bk.cut_at_junctions(0, 12, [6, 12]) == [(0, 6), (6, 12)]
    assert bk.cut_at_junctions(3, 9, [6, 12]) == [(3, 6), (6, 9)]
    assert bk.cut_at_junctions(0, 6, [6, 12]) == [(0, 6)] and bk.cut_at_junctions(6, 12, [6, 12]) == [(6, 12)]
    assert bk.coding_interval(g, 0, 6) == (3, 9) and bk.coding_interval(g, 8, 11) == (17, 20)
    with pytest.raises(bk.BlocksError, match="do not lie in one exon"):
        bk.coding_interval(g, 3, 9)


def test_exon_map_of_a_minus_strand_gene_runs_from_its_last_piece():
    g = gene("M", -1, [(3, 10), (15, 20)])
    assert bk.coding_pieces(g) == [(15, 20), (3, 10)]  # the direction of the gene
    assert bk.exon_ends(g) == [5, 12]
    genome = tn.encode(GENOME)
    coding = letters(bk.coding_sequence(g, genome))
    assert coding == revcomp(GENOME[15:20]) + revcomp(GENOME[3:10]) == revcomp(GENOME[3:10] + GENOME[15:20])
    assert bk.coding_interval(g, 0, 5) == (15, 20) and bk.coding_interval(g, 5, 12) == (3, 10)
    assert bk.coding_interval(g, 0, 2) == (18, 20)  # the first coding bases are the last positions
    assert bk.coding_interval(g, 5, 8) == (7, 10)


@pytest.mark.parametrize(
    ("cds", "ends"),
    [
        ([(3, 10), (15, 20)], [5, 12]),  # the junction after the second base of codon 2
        ([(3, 11), (16, 20)], [4, 12]),  # after the first base of codon 2
    ],
)
def test_cds_blocks_are_cut_at_a_junction_inside_a_codon(cds, ends):
    g = gene("M", -1, cds)
    genome = tn.encode(GENOME)
    coding = letters(bk.coding_sequence(g, genome))
    assert bk.exon_ends(g) == ends and len(coding) == 12
    # the codon alignment: codons 1-2, a gap of one codon in the Human sequence, codons 3-4
    human = coding[:6] + "---" + coding[6:]
    other = coding[:6] + "GGG" + coding[6:]
    blocks = bk.good_triplet_blocks([human, other, other])
    assert blocks == [(0, 6), (9, 15)]
    pieces = bk.cds_pieces(human, g, blocks)
    junction = ends[0]
    assert [len(codes) for _, codes in pieces] == [junction, 6 - junction, 6]  # the pieces are not multiples of three
    assert "".join(letters(codes) for _, codes in pieces) == coding
    for (start, stop), codes in pieces:
        # read in the direction of the gene: the reverse complement of the plus strand
        assert letters(codes) == revcomp(GENOME[start:stop])
    assert [interval for interval, _ in pieces][0] == (cds[1][0], cds[1][1])  # the last piece of the genome comes first
    counts = bk.RegionBlocks(len(GENOME))
    counts.add(pieces)
    assert (counts.n_blocks, counts.length) == (3, 12)
    # windows: junction - 2 (if any), none in the short piece, 4 in the last
    assert counts.n_triplets == max(0, junction - 2) + max(0, 6 - junction - 2) + 4


def test_cds_block_of_a_plus_strand_gene_with_a_junction():
    g = gene("P", 1, [(3, 9), (15, 21)])
    coding = GENOME[3:9] + GENOME[15:21]
    pieces = bk.cds_pieces(coding, g, [(0, 12)])
    assert [(interval, letters(codes)) for interval, codes in pieces] == [((3, 9), GENOME[3:9]), ((15, 21), GENOME[15:21])]
    with pytest.raises(bk.BlocksError, match="holds a gap in the Human sequence"):
        bk.cds_pieces(coding[:3] + "---" + coding[3:], g, [(0, 9)])


# ---- adding up


def test_region_blocks_add_tables_lengths_and_blocks():
    counts = bk.RegionBlocks(20)
    counts.add([])  # a fragment without a block is not a fragment used
    counts.add([((0, 4), tn.encode("ACGT")), ((10, 13), tn.encode("TTT"))])
    counts.add([((2, 4), tn.encode("GT")), ((12, 17), tn.encode("TACGT"))])
    assert (counts.n_fragments, counts.n_blocks, counts.length, counts.n_triplets) == (2, 4, 14, 6)
    assert tn.table_as_dict(counts.table) == {"ACG": 2, "CGT": 2, "TTT": 1, "TAC": 1}
    # 14 bases on 11 distinct positions: 2, 3 and 12 are held twice and counted twice
    assert counts.held_twice() == (11, 3)
    assert bk.RegionBlocks().held_twice() is None
    with pytest.raises(bk.BlocksError, match="outside a chromosome"):
        counts.add([((18, 22), tn.encode("ACGT"))])
    with pytest.raises(bk.BlocksError, match="4 bases is placed at 0-3"):
        counts.add([((0, 3), tn.encode("ACGT"))])


# ---- the check against the filtered file


def filtered_file(tmp_path, human="ACGTTTGGG", chimp="ACGTTAGGG", orang="ACCTTTGGG"):
    path = tmp_path / "trinucleotide_filtered.fa"
    path.write_text(f">Human\n{human}\n>Orangutan\n{orang}\n>Chimpanzee\n{chimp}\n")
    return path


def test_filtered_alignment_is_taken_stretch_by_stretch(tmp_path):
    filtered = bk.FilteredAlignment(filtered_file(tmp_path), "utr5")
    assert filtered.length == 9
    filtered.take("a.fa", {"Human": b"ACG", "Chimpanzee": b"ACG", "Orangutan": b"ACC"})
    filtered.take("b.fa", {"Human": b"TTTGGG", "Chimpanzee": b"TTAGGG", "Orangutan": b"TTTGGG"})
    filtered.finish(9)
    with pytest.raises(bk.BlocksError, match="alnstat file says 12"):
        filtered.finish(12)


def test_filtered_alignment_names_the_first_difference(tmp_path):
    filtered = bk.FilteredAlignment(filtered_file(tmp_path), "utr5")
    filtered.take("a.fa", {"Human": b"ACG", "Chimpanzee": b"ACG", "Orangutan": b"ACC"})
    with pytest.raises(bk.BlocksError, match=r"utr5: the blocks of b.fa are not the next 6 columns .* Chimpanzee differs at column 5 of the file \(2 columns into the fragment\)"):
        filtered.take("b.fa", {"Human": b"TTTGGG", "Chimpanzee": b"TTTGGG", "Orangutan": b"TTTGGG"})


def test_filtered_alignment_must_be_used_up_and_not_run_out(tmp_path):
    filtered = bk.FilteredAlignment(filtered_file(tmp_path), "utr5")
    filtered.take("a.fa", {"Human": b"ACG", "Chimpanzee": b"ACG", "Orangutan": b"ACC"})
    with pytest.raises(bk.BlocksError, match="the blocks hold 3 columns, .* holds 9"):
        filtered.finish(9)
    with pytest.raises(bk.BlocksError, match="the file ends after 6 of them"):
        filtered.take("b.fa", {"Human": b"TTTGGGAAA", "Chimpanzee": b"TTAGGGAAA", "Orangutan": b"TTTGGGAAA"})


def test_filtered_alignment_refuses_a_file_that_is_not_the_three_species(tmp_path):
    path = tmp_path / "x.fa"
    path.write_text(">Human\nACG\n>Chimpanzee\nACG\n")
    with pytest.raises(bk.BlocksError, match="holds the sequences"):
        bk.FilteredAlignment(path)
    path.write_text(">Human\nACG\n>Chimpanzee\nACG\n>Orangutan\nAC\n")
    with pytest.raises(bk.BlocksError, match="different lengths"):
        bk.FilteredAlignment(path)
    assert numpy.array_equal(bk.reverse_complement(tn.encode("AACG")), tn.encode("CGTT"))
