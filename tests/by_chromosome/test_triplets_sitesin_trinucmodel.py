"""Tests of ``ud triplets-sitesin-trinucmodel`` on a made-up chromosome (docs/by_chromosome/human_seqtodo_plan.md, chunk 6).

The raw fragments are written here. The filtered alignments the command reads are written by the
real stages: the cds alignment by stage 1, those of the other regions, with their alnstat files and
stretches tables, by stage 3 with its gap flank. What the stage must count is worked out a second
way, base by base and without the stretches tables: a column is kept when it lies more than the
flank from every gap and its trinucleotide, read from the first column of its slice, holds only
bases in the three species; a kept position is in a piece with its neighbour when both lie in the
same run of kept trinucleotides, are next to each other on the genome and are read in the same
direction; the trinucleotides of a piece are then read off the chromosome itself.
"""

import collections
import csv
import random

import pytest
from click.testing import CliRunner

from estimating_ud import blocks_sitesin_trinucmodel as bk
from estimating_ud import genic_coords as gc
from estimating_ud import regions
from estimating_ud import triplet_counts as tn
from estimating_ud.by_chromosome import align_cds, filter_noncds
from estimating_ud.by_chromosome import triplets_sitesin_trinucmodel as stage

CHRM = "22"
LENGTH = 5000
STOPS = ("TAA", "TAG", "TGA")
SENSE = [a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT" if a + b + c not in STOPS]
TESTED = ("cds", "utr5", "utr3", "introns", "distalIG", "intergenic_RNA")
NONCDS_TESTED = TESTED[1:]
FLANK = regions.GAP_FLANK  # the gap flank of stage 3
COUNT_FOLDER = "human_triplets_sitesin_trinucmodel_gapflank_6bpomitted"


def revcomp(sequence):
    return sequence[::-1].translate(str.maketrans("ACGT?-N", "TGCA?-N"))


def gene(name, strand, exons, cds):
    return gc.Gene(stable_id=name, seqid=CHRM, start=min(s for s, _ in exons), stop=max(e for _, e in exons),
                   strand=strand, exons=tuple(exons), cds=tuple(cds))


# P + exons 300-520 600-720 800-1000, cds 400-520 600-720 800-860 (300 bases): utr5 300-400, utr3 860-1000
# M - exons 1500-1700 1800-1951 2050-2300, cds 1642-1700 1800-1951 2050-2150 (309 bases; read from 2150 down,
#     so its junctions come after 100 and 251 coding bases, inside a codon): utr5 2150-2300, utr3 1500-1642
# Q + one exon 2600-3000, cds 2700-2850: utr5 2600-2700, utr3 2850-3000
# R - one exon 2950-3400, cds 3100-3250: utr3 2950-3100, utr5 3250-3400
#     -> utr3 2850-2950 is of a plus-strand gene, 2950-3000 of both strands (strand 0), 3000-3100 of a minus-strand gene
# D + one exon 4200-4400, cds 4250-4312: 62 bases, not a multiple of three and without a stop codon, as the
#     real genes of this kind are (an incomplete coding sequence); stage 1 aligns it (decision 19)
GENES = [
    gene("P", 1, [(300, 520), (600, 720), (800, 1000)], [(400, 520), (600, 720), (800, 860)]),
    gene("M", -1, [(1500, 1700), (1800, 1951), (2050, 2300)], [(1642, 1700), (1800, 1951), (2050, 2150)]),
    gene("Q", 1, [(2600, 3000)], [(2700, 2850)]),
    gene("R", -1, [(2950, 3400)], [(3100, 3250)]),
    gene("D", 1, [(4200, 4400)], [(4250, 4312)]),
]
BY_ID = {g.stable_id: g for g in GENES}


def chromosome(seed=11):
    """5,000 random bases in which every gene holds an open reading frame; it ends in a stop codon unless
    its length is not a multiple of three."""
    rng = random.Random(seed)
    bases = [rng.choice("ACGT") for _ in range(LENGTH)]
    for g in GENES:
        length = gc.total(gc.merge(g.cds))
        if length % 3:
            coding = "".join(rng.choice(SENSE) for _ in range(length // 3)) + "AC"[: length % 3]
        else:
            coding = "".join(rng.choice(SENSE) for _ in range(length // 3 - 1)) + "TAA"
        on_plus = coding if g.strand == 1 else revcomp(coding)
        at = 0
        for start, stop in gc.merge(g.cds):
            bases[start:stop] = on_plus[at:at + stop - start]
            at += stop - start
    return "".join(bases)


def mutated(sequence, n, rng, codons=False):
    """``sequence`` with ``n`` bases changed; with ``codons`` no stop codon is made."""
    out = list(sequence)
    done = 0
    while done < n:
        i = rng.randrange(len(out))
        new = rng.choice([b for b in "ACGT" if b != out[i]])
        if codons:
            codon = out[i - i % 3:i - i % 3 + 3]
            codon[i % 3] = new
            if "".join(codon) in STOPS:
                continue
        out[i] = new
        done += 1
    return "".join(out)


def write_fasta(path, records):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("".join(f">{name}\n{seq}\n" for name, seq in records))


def fragment(sequence, start, stop, strand, rng, human_gap=None, masked=None, orang_gap=None, chimp_n=None, extra=()):
    """Records of one aligned fragment holding the positions ``start``-``stop`` of the Human genome.

    ``human_gap`` (column, length) puts a gap in the Human record; ``masked`` (first, last) masks
    columns of the Human record; ``orang_gap`` (first, last) and ``chimp_n`` (a column) spoil columns
    of the other species. Columns are those of the alignment as written, after the Human gap.
    """
    human = sequence[start:stop] if strand == 1 else revcomp(sequence[start:stop])
    chimp, orang = mutated(human, 4, rng), mutated(human, 8, rng)
    if human_gap:
        column, length = human_gap
        human = human[:column] + "-" * length + human[column:]
        chimp = chimp[:column] + "".join(rng.choice("ACGT") for _ in range(length)) + chimp[column:]
        orang = orang[:column] + "".join(rng.choice("ACGT") for _ in range(length)) + orang[column:]
    if masked:
        human = human[:masked[0]] + "?" * (masked[1] - masked[0]) + human[masked[1]:]
    if orang_gap:
        orang = orang[:orang_gap[0]] + "-" * (orang_gap[1] - orang_gap[0]) + orang[orang_gap[1]:]
    if chimp_n is not None:
        chimp = chimp[:chimp_n] + "N" + chimp[chimp_n + 1:]
    return [
        (f"homo_sapiens:{CHRM}:{start}-{stop}:{strand}", human),
        (f"pan_troglodytes:{CHRM}:{start + 7}-{stop + 7}:1", chimp),
        (f"pongo_abelii:{CHRM}:{start + 9}-{stop + 9}:-1", orang),
        *extra,
    ]


def write_raw(root, sequence, seed=3):
    """The raw folders of cds and five other regions on chromosome 22."""
    rng = random.Random(seed)

    def raw(region, name, records):
        write_fasta(regions.raw_dir(root, region, CHRM) / name, records)

    # cds: unaligned coding sequences, one file per gene. Orangutan lacks one codon and Chimpanzee
    # holds an N, so the alignment has a gap and the filter has something to drop.
    for g in GENES:
        coding = bk.coding_sequence(g, tn.encode(sequence))
        human = "".join(tn.BASES[c] for c in coding)
        body = human[:len(human) - len(human) % 3 - 3]  # without the last codon (the stop) and a partial one
        chimp = mutated(body, 4, rng, codons=True)
        orang = mutated(body, 8, rng, codons=True)
        chimp = chimp[:31] + "N" + chimp[32:]
        orang = orang[:60] + orang[63:]
        raw("cds", f"{g.stable_id}.fa", [
            (f"homo_sapiens-{g.stable_id}", human),
            (f"pan_troglodytes-C{g.stable_id}", chimp + "TAA"),
            (f"pongo_abelii-O{g.stable_id}", orang + "TAG"),
            (f"gorilla_gorilla-G{g.stable_id}", body + "TGA"),
        ])
    # a gene with two Chimpanzee records and one without Orangutan: not one-to-one
    human = "".join(tn.BASES[c] for c in bk.coding_sequence(BY_ID["Q"], tn.encode(sequence)))
    raw("cds", "TWO.fa", [("homo_sapiens-TWO", human), ("pan_troglodytes-a", human), ("pan_troglodytes-b", human), ("pongo_abelii-c", human)])
    raw("cds", "LONE.fa", [("homo_sapiens-LONE", human), ("pan_troglodytes-a", human)])

    # utr5: of a plus-strand gene; of a minus-strand gene on a plus record; of a minus-strand gene on a minus record
    raw("utr5", f"homo_sapiens-{CHRM}-300-400.fa", fragment(sequence, 300, 400, 1, rng, orang_gap=(40, 47)))
    raw("utr5", f"homo_sapiens-{CHRM}-2150-2300.fa", fragment(sequence, 2150, 2300, 1, rng, masked=(20, 31), chimp_n=100))
    raw("utr5", f"homo_sapiens-{CHRM}-3250-3400.fa", fragment(sequence, 3250, 3400, -1, rng, human_gap=(50, 4)))
    # utr3: one fragment over a stretch of each strand (plus, both, minus); a plus-strand gene on a minus
    # record; and one interval that came out as two fragments
    raw("utr3", f"homo_sapiens-{CHRM}-2850-3100.fa", fragment(sequence, 2850, 3100, 1, rng, orang_gap=(200, 202)))
    raw("utr3", f"homo_sapiens-{CHRM}-860-1000.fa", fragment(sequence, 860, 1000, -1, rng, masked=(64, 70)))
    raw("utr3", f"homo_sapiens-{CHRM}-1500-1642-0.fa", fragment(sequence, 1500, 1570, 1, rng))
    raw("utr3", f"homo_sapiens-{CHRM}-1500-1642-1.fa", fragment(sequence, 1570, 1642, -1, rng, chimp_n=5))
    # introns: a minus record; a fragment with two Human records and one without Orangutan (both dropped);
    # one with a Gorilla record full of gaps (used, Gorilla ignored)
    raw("introns", f"homo_sapiens-{CHRM}-520-600.fa", fragment(sequence, 520, 600, -1, rng, human_gap=(31, 5), masked=(60, 66)))
    two = fragment(sequence, 720, 800, 1, rng)
    raw("introns", f"homo_sapiens-{CHRM}-720-800-0.fa", [*two, (f"homo_sapiens:{CHRM}:4000-4080:1", two[0][1])])
    raw("introns", f"homo_sapiens-{CHRM}-720-800-1.fa", fragment(sequence, 720, 800, 1, rng)[:2])
    raw("introns", f"homo_sapiens-{CHRM}-1700-1800.fa",
        fragment(sequence, 1700, 1800, 1, rng, extra=[(f"gorilla_gorilla:{CHRM}:1-90:1", "-" * 50 + "A" * 50)]))
    # distalIG: named as eti names a fragment of an interval; one position range held by two fragments
    raw("distalIG", f"homo_sapiens-{CHRM}-3500-3900-0.fa", fragment(sequence, 3500, 3700, 1, rng, human_gap=(100, 7), orang_gap=(150, 160)))
    raw("distalIG", f"homo_sapiens-{CHRM}-3500-3900-1.fa", fragment(sequence, 3650, 3900, -1, rng, masked=(10, 14), chimp_n=120))
    # intergenic_RNA: read on the plus strand whatever the record; a minus record with a gap and a masked
    # repeat, and a plus record
    raw("intergenic_RNA", f"homo_sapiens-{CHRM}-4450-4650.fa", fragment(sequence, 4450, 4650, -1, rng, human_gap=(80, 3), masked=(140, 152)))
    raw("intergenic_RNA", f"homo_sapiens-{CHRM}-4700-4790.fa", fragment(sequence, 4700, 4790, 1, rng, orang_gap=(30, 31)))


def filter_with_the_pipeline(root):
    """The filtered trinucleotide alignment of every tested region: stage 1, and stage 3 with its gap flank."""
    align_cds.run(CHRM, "trinuc", root)
    filter_noncds.run(CHRM, "trinuc", root, regions=NONCDS_TESTED, flank=FLANK)


@pytest.fixture(scope="module")
def made_up(tmp_path_factory):
    """(data root, chromosome): raw fragments and the filtered alignments the pipeline makes of them."""
    root = tmp_path_factory.mktemp("sitesin_trinucmodel")
    sequence = chromosome()
    write_raw(root, sequence)
    filter_with_the_pipeline(root)
    return root, sequence


@pytest.fixture
def reference(monkeypatch, made_up):
    root, sequence = made_up
    monkeypatch.setattr(stage, "load_reference", lambda data_root, chrm: stage.Reference(GENES, tn.encode(sequence)))
    return root, sequence


# ---- what the stage must count, worked out base by base


def strand_of_position(region):
    """{position: 1, -1 or 0} for utr5 or utr3: which strands the genes that own the position are on."""
    owners = collections.defaultdict(set)
    for g in GENES:
        for start, stop in getattr(gc.gene_parts(g), region):
            for position in range(start, stop):
                owners[position].add(g.strand)
    return {position: (strands.pop() if len(strands) == 1 else 0) for position, strands in owners.items()}


def slices_by_hand(seqs, flank):
    """[start, stop) of the runs of columns that lie more than ``flank`` columns from every gap of ``seqs``."""
    n = len(seqs[0])
    gap = [any(seq[column] == "-" for seq in seqs) for column in range(n)]
    free = [not any(gap[max(0, column - flank):column + flank + 1]) for column in range(n)]
    found, start = [], None
    for column in range(n + 1):
        if column < n and free[column]:
            start = column if start is None else start
        elif start is not None:
            found.append((start, column))
            start = None
    return found


def kept_bases_of_fragment(records, separator, flank=None):
    """[(block number, Human base number)] of the columns the filter keeps, or None if the fragment is dropped.

    Without ``flank`` the trinucleotides are read from the first column of the fragment (stage 1, cds).
    With it they are read from the first column of each slice (stage 3).
    """
    seqs = collections.defaultdict(list)
    for name, seq in records:
        seqs[name.split(separator)[0]].append(seq)
    species = ("homo_sapiens", "pan_troglodytes", "pongo_abelii")
    if any(len(seqs[s]) != 1 for s in species):
        return None
    human, chimp, orang = (seqs[s][0] for s in species)
    slices = [(0, len(human))] if flank is None else slices_by_hand((human, chimp, orang), flank)
    kept, block = [], 0
    for start, stop in slices:
        in_block = False
        for column in range(start, stop - (stop - start) % 3, 3):
            good = all(c in "ACGT" for seq in (human, chimp, orang) for c in seq[column:column + 3])
            if good:
                if not in_block:
                    block += 1
                base = sum(c != "-" for c in human[:column])
                kept += [(block, base + i) for i in range(3)]
            in_block = good
    return kept


def pieces_from_bases(kept, place, read_strand):
    """Cut the kept bases into pieces: [(positions in reading order, strand read on)].

    ``place(base number)`` is the position on the genome and ``read_strand(position)`` the strand a
    position is read on. Two bases next to each other in the fragment stay in one piece when they
    are in the same block, next to each other on the genome, and read on the same strand value.
    """
    pieces = []
    for (block, base), (previous_block, previous_base) in zip(kept, [(None, None), *kept]):
        position = place(base)
        joined = (
            pieces
            and block == previous_block
            and abs(position - place(previous_base)) == 1
            and read_strand(position) == read_strand(place(previous_base))
        )
        if joined:
            pieces[-1][0].append(position)
        else:
            pieces.append(([position], read_strand(position)))
    return pieces


def count_pieces(sequence, pieces):
    """(pieces, bases, trinucleotide counts) with every piece read off the chromosome."""
    table = collections.Counter()
    length = 0
    for positions, strand in pieces:
        start, stop = min(positions), max(positions) + 1
        assert stop - start == len(positions)
        read = sequence[start:stop] if (strand or 1) == 1 else revcomp(sequence[start:stop])
        table.update(read[i:i + 3] for i in range(len(read) - 2))
        length += len(read)
    return len(pieces), length, dict(table)


def by_hand(root, sequence, region):
    """(fragments used, pieces, bases, trinucleotide counts, [positions]) of a non-cds region."""
    strands = strand_of_position(region) if region in bk.UTR_REGIONS else None
    pieces, n_fragments, positions = [], 0, []
    for path in sorted(regions.raw_dir(root, region, CHRM).glob("*.fa")):
        records = [(name, seq.decode()) for name, seq in bk.read_fasta(path)]
        kept = kept_bases_of_fragment(records, ":", FLANK)
        if not kept:
            continue
        n_fragments += 1
        name = next(name for name, _ in records if name.startswith("homo_sapiens"))
        _, _, span, strand = name.split(":")
        start, stop = (int(x) for x in span.split("-"))
        place = (lambda base: start + base) if strand == "1" else (lambda base: stop - 1 - base)
        found = pieces_from_bases(kept, place, (lambda position: strands[position]) if strands else (lambda position: 1))
        if strands is None:
            found = [(p, 1) for p, _ in found]
        pieces += found
        positions += [position for p, _ in found for position in p]
    return (n_fragments, *count_pieces(sequence, pieces), positions)


def cds_by_hand(root, sequence, leave_out=("D",)):
    """The same for cds, from the codon alignment of each gene made again here."""
    app = align_cds.gene_alignment_app()
    pieces, n_fragments, left_out = [], 0, 0
    for path in sorted(regions.raw_dir(root, "cds", CHRM).glob("*.fa")):
        aligned = app(str(path))
        if not aligned:
            continue
        seqs = aligned.to_dict()
        records = [(f"{species}-x", seqs[name]) for species, name in bk.SPECIES.items()]
        kept = kept_bases_of_fragment(records, "-")
        if not kept:
            continue
        if path.stem in leave_out:
            left_out += len(kept)
            continue
        n_fragments += 1
        g = BY_ID[path.stem]
        # the position of every coding base, in the direction of the gene
        coding_positions = [p for start, stop in gc.merge(g.cds) for p in range(start, stop)]
        if g.strand == -1:
            coding_positions.reverse()
        found = pieces_from_bases(kept, lambda base: coding_positions[base], lambda position: g.strand)
        pieces += found
    return n_fragments, *count_pieces(sequence, pieces), left_out


def read_table(path):
    with open(path, newline="") as handle:
        header, *rows = csv.reader(handle)
    return header, {row[0]: row for row in rows}


def row_as_counts(header, row):
    return int(row[2]), int(row[3]), int(row[4]), {name: int(n) for name, n in zip(header[7:], row[7:]) if int(n)}


def stretches_of(root, region):
    """(Human bases of the filtered alignment as codes, its stretches) of a non-cds region."""
    filtered = bk.FilteredAlignment(regions.filtered_fasta(root, region, CHRM, "trinuc", FLANK))
    table = regions.stretches_csv(root, region, CHRM, "trinuc", FLANK)
    return tn.encode(filtered.seqs["Human"]), bk.read_stretches(table, filtered.length)


# ---- the stage


def test_path_helpers(tmp_path):
    assert regions.human_triplets_sitesin_trinucmodel_csv(tmp_path, "7", 6) == tmp_path / COUNT_FOLDER / "chrm7.csv"
    assert regions.human_triplets_sitesin_trinucmodel_csv(tmp_path, "7", 10).parent.name == "human_triplets_sitesin_trinucmodel_gapflank_10bpomitted"
    # without a flank: the folder of the tables of 2026-12-08, which nothing writes any more
    assert regions.human_triplets_sitesin_trinucmodel_csv(tmp_path, "7", None).parent.name == "human_triplets_sitesin_trinucmodel"
    with pytest.raises(TypeError):
        regions.human_triplets_sitesin_trinucmodel_csv(tmp_path, "7")
    regions.write_alnstat(tmp_path / "x_alnstat.txt", 1234)
    assert regions.read_alnstat(tmp_path / "x_alnstat.txt") == 1234
    (tmp_path / "bad.txt").write_text("length 12")
    with pytest.raises(ValueError, match="alignment length"):
        regions.read_alnstat(tmp_path / "bad.txt")


def test_the_made_up_chromosome_is_what_the_comments_say(made_up):
    root, sequence = made_up
    genome = tn.encode(sequence)
    assert bk.exon_ends(BY_ID["M"]) == [100, 251, 309]  # junctions inside a codon: 100 = 3 x 33 + 1, 251 = 3 x 83 + 2
    assert bk.exon_ends(BY_ID["P"]) == [120, 240, 300]
    assert len(bk.coding_sequence(BY_ID["D"], genome)) == 62
    utr3 = strand_of_position("utr3")
    assert {utr3[p] for p in range(2850, 2950)} == {1} and {utr3[p] for p in range(2950, 3000)} == {0}
    assert {utr3[p] for p in range(3000, 3100)} == {-1}
    assert regions.filtered_fasta(root, "cds", CHRM, "trinuc").name == "trinucleotide_filtered.fa"
    for region in TESTED:
        # cds takes no flank, whatever is passed
        assert regions.filtered_fasta(root, region, CHRM, "trinuc", FLANK).is_file()
    for region in NONCDS_TESTED:
        assert regions.filtered_fasta(root, region, CHRM, "trinuc", FLANK).name == "trinucleotide_filtered_gapflank_6bpomitted.fa"
        assert regions.stretches_csv(root, region, CHRM, "trinuc", FLANK).is_file()
        # the files of the filter without a flank are not there: nothing reads them
        assert not regions.filtered_fasta(root, region, CHRM, "trinuc").exists()
        # the gap flank removed something: fewer columns than the trinucleotides of whole fragments
        whole = sum(
            len(kept_bases_of_fragment([(n, q.decode()) for n, q in bk.read_fasta(path)], ":") or ())
            for path in regions.raw_dir(root, region, CHRM).glob("*.fa")
        )
        assert regions.read_alnstat(regions.alnstat_path(root, region, CHRM, "trinuc", FLANK)) < whole, region


def test_run_counts_the_stretches_of_every_region(reference):
    root, sequence = reference
    lines = []
    path = stage.run(CHRM, root, FLANK, regions=TESTED, report=lines.append)
    assert path == root / COUNT_FOLDER / f"chrm{CHRM}.csv"
    header, rows = read_table(path)
    assert header[:7] == ["Region", "Chromosome", "n_fragments", "n_blocks", "length", "aln_length", "n_triplets"]
    assert header[7:] == list(tn.TRINUCLEOTIDES) and len(header) == 71
    assert list(rows) == list(TESTED) and {row[1] for row in rows.values()} == {CHRM}

    for region in NONCDS_TESTED:
        n_fragments, n_blocks, length, table, positions = by_hand(root, sequence, region)
        assert row_as_counts(header, rows[region]) == (n_fragments, n_blocks, length, table), region
        assert int(rows[region][6]) == sum(table.values())
        # the length is that of the filtered alignment the constraint is fitted on, and the table says so
        assert length == regions.read_alnstat(regions.alnstat_path(root, region, CHRM, "trinuc", FLANK)), region
        assert int(rows[region][5]) == length
        distinct = len(set(positions))
        assert f"{distinct} distinct positions" in next(line for line in lines if line.startswith(f"{region}: ") and "blocks" in line)

    # what each region was built to show
    assert int(rows["utr5"][2]) == 3 and int(rows["utr3"][2]) == 4
    assert int(rows["introns"][2]) == 2  # two of the four intron fragments are not one-to-one: stage 3 skipped them
    introns = next(line for line in lines if line.startswith("introns: ") and "stretches" in line)
    assert " stretches of 2 fragments, " in introns and introns.endswith("columns of trinucleotide_filtered_gapflank_6bpomitted.fa")
    # the two distalIG fragments both hold 3666-3700: counted twice (decision 13), and reported
    distal = next(line for line in lines if line.startswith("distalIG: ") and "blocks" in line)
    assert "held by more than one block" in distal and " 0 held" not in distal
    assert next(line for line in lines if line.startswith("utr5: ") and "blocks" in line).count(" 0 held by more than one block") == 1


@pytest.mark.parametrize("region", ["introns", "distalIG", "intergenic_RNA"])
def test_a_record_written_on_the_minus_strand_is_read_on_the_plus_strand(reference, region):
    root, sequence = reference
    human, stretches = stretches_of(root, region)
    assert {stretch.strand for stretch in stretches} >= {-1}  # the region holds a minus record
    header, rows = read_table(stage.run(CHRM, root, FLANK, regions=(region,)))
    # every stretch read off the plus strand of the chromosome, wherever its record is written
    plus = collections.Counter()
    for stretch in stretches:
        read = sequence[stretch.genome_start:stretch.genome_stop]
        plus.update(read[i:i + 3] for i in range(len(read) - 2))
    assert row_as_counts(header, rows[region])[3] == dict(plus)
    # counted as the filtered file holds them, the minus records would give other trinucleotides
    as_written = bk.RegionBlocks()
    for stretch in stretches:
        as_written.add([((stretch.genome_start, stretch.genome_stop), human[stretch.aln_start:stretch.aln_stop])])
    assert as_written.n_triplets == sum(plus.values()) and tn.table_as_dict(as_written.table) != dict(plus)


def test_utr_blocks_are_cut_where_the_strand_changes(reference):
    root, sequence = reference
    _, _, _, _, positions = by_hand(root, sequence, "utr3")
    # the fragment over 2850-3100 holds kept bases on both sides of 2950 and of 3000, so it was cut there
    assert {2949, 2950, 2999, 3000} <= set(positions)
    path = stage.run(CHRM, root, FLANK, regions=("utr3",))
    header, rows = read_table(path)
    n_fragments, n_blocks, length, table, _ = by_hand(root, sequence, "utr3")
    assert row_as_counts(header, rows["utr3"]) == (n_fragments, n_blocks, length, table)
    # reading every stretch on the plus strand instead gives fewer pieces and other trinucleotides
    counts = bk.RegionBlocks()
    human, stretches = stretches_of(root, "utr3")
    for stretch in stretches:
        counts.add(bk.stretch_pieces(human[stretch.aln_start:stretch.aln_stop], stretch))
    assert counts.length == length and counts.n_blocks == len(stretches) < n_blocks
    assert tn.table_as_dict(counts.table) != table


def test_cds_is_aligned_again_cut_at_exon_junctions_and_decision_19_genes_are_left_out(reference):
    root, sequence = reference
    lines = []
    path = stage.run(CHRM, root, FLANK, regions=("cds",), report=lines.append)
    header, rows = read_table(path)
    n_fragments, n_blocks, length, table, left_out = cds_by_hand(root, sequence)
    assert row_as_counts(header, rows["cds"]) == (n_fragments, n_blocks, length, table)
    assert n_fragments == 4  # P, M, Q and R; TWO and LONE are not one-to-one, D is left out
    assert "cds: 7 genes, 5 aligned, 4 counted" in lines
    # D entered the comparison with the filtered file and was then left out: the cds length is below
    # that of the filtered alignment by exactly its bases, and the table holds both lengths
    assert left_out > 0
    assert length + left_out == regions.read_alnstat(regions.alnstat_path(root, "cds", CHRM, "trinuc")) == int(rows["cds"][5])
    assert any(line.startswith("cds: D left out (decision 19): Human coding length 62") and f"{left_out} bases" in line for line in lines)
    assert int(rows["cds"][6]) == sum(table.values())
    # the cds alignment has no gap flank: another flank reads the same file and gives the same row
    other = tmp_cds_row(root, flank=2)
    assert other == rows["cds"]
    # the junctions of M fall inside a codon, so some pieces are not multiples of three
    aligned = align_cds.gene_alignment_app()(str(regions.raw_dir(root, "cds", CHRM) / "M.fa")).to_dict()
    blocks = bk.good_triplet_blocks([aligned[name] for name in bk.NAMES])
    pieces = bk.cds_pieces(aligned["Human"], BY_ID["M"], blocks)
    assert any(len(codes) % 3 for _, codes in pieces) and len(pieces) > len(blocks)
    assert {2050, 1950, 1800, 1699} <= {p for (start, stop), _ in pieces for p in (start, stop - 1)}  # cut at the exon ends


def tmp_cds_row(root, flank):
    path = stage.run(CHRM, root, flank, regions=("cds",))
    assert path.parent.name == f"human_triplets_sitesin_trinucmodel_gapflank_{flank}bpomitted"
    row = read_table(path)[1]["cds"]
    path.unlink()
    path.parent.rmdir()
    return row


def test_a_cds_gene_that_is_not_the_annotated_one_stops_the_stage(monkeypatch, made_up, tmp_path):
    root, sequence = made_up
    moved = [g if g.stable_id != "Q" else gene("Q", 1, [(2600, 3000)], [(2703, 2853)]) for g in GENES]
    monkeypatch.setattr(stage, "load_reference", lambda data_root, chrm: stage.Reference(moved, tn.encode(sequence)))
    monkeypatch.setattr(stage, "human_triplets_sitesin_trinucmodel_csv", lambda data_root, chrm, flank: tmp_path / "out.csv")
    with pytest.raises(bk.BlocksError, match=r"chromosome 22: no table written: cds: the exon junctions of these genes cannot be placed: Q \(its Human record"):
        stage.run(CHRM, root, FLANK, regions=("cds", "utr5"))
    assert not (tmp_path / "out.csv").exists()

    without = [g for g in GENES if g.stable_id != "R"]
    monkeypatch.setattr(stage, "load_reference", lambda data_root, chrm: stage.Reference(without, tn.encode(sequence)))
    with pytest.raises(bk.BlocksError, match=r"R \(not a protein-coding gene of chromosome 22"):
        stage.run(CHRM, root, FLANK, regions=("cds",))
    assert not (tmp_path / "out.csv").exists()


def test_the_flank_has_no_default_and_names_what_is_read(reference):
    root, _ = reference
    with pytest.raises(TypeError):
        stage.run(CHRM, root)
    for flank in (None, -1, "6"):
        with pytest.raises(ValueError, match="gap flank"):
            stage.run(CHRM, root, flank, regions=("utr5",))
    # stage 3 was run with a flank of 6: there is nothing to count for another
    with pytest.raises(FileNotFoundError, match="trinucleotide_filtered_gapflank_2bpomitted.fa is missing"):
        stage.run(CHRM, root, 2, regions=("utr5",))


@pytest.fixture
def copy_of(reference, tmp_path):
    """A copy of the made-up data root that a test may spoil, holding the count table of a run that went well."""
    import shutil

    root, sequence = reference
    copy = tmp_path / "root"
    shutil.copytree(root, copy)
    stage.run(CHRM, copy, FLANK, regions=TESTED)
    assert count_table(copy).exists()
    return copy


def count_table(root):
    return regions.human_triplets_sitesin_trinucmodel_csv(root, CHRM, FLANK)


def change_filtered(root, region, change, alnstat=False):
    """Write the filtered alignment of ``region`` again with ``change(name, sequence)``; with ``alnstat`` its length too."""
    path = regions.filtered_fasta(root, region, CHRM, "trinuc", FLANK)
    records = dict(bk.read_fasta(path))
    records = {name: change(name, seq.decode()) for name, seq in records.items()}
    write_fasta(path, records.items())
    if alnstat:
        regions.write_alnstat(regions.alnstat_path(root, region, CHRM, "trinuc", FLANK), len(records["Human"]))


def change_stretches(root, region, change):
    """Write the stretches table of ``region`` again with ``change(rows)``, rows as lists of text fields."""
    path = regions.stretches_csv(root, region, CHRM, "trinuc", FLANK)
    with path.open(newline="") as handle:
        header, *rows = csv.reader(handle)
    with path.open("w", newline="") as handle:
        csv.writer(handle, lineterminator="\n").writerows([header, *change(rows)])


def one_base(species, column=40):
    def change(name, seq):
        if name != species:
            return seq
        return seq[:column] + ("A" if seq[column] != "A" else "C") + seq[column + 1:]

    return change


def test_the_check_fails_when_one_human_base_of_a_filtered_alignment_is_not_the_genome(copy_of):
    change_filtered(copy_of, "introns", one_base("Human"))
    # the copy holds the table of an earlier run: it must not survive a run that stops
    with pytest.raises(bk.BlocksError, match=r"no table written: introns: homo_sapiens-22-.*\.fa: the Human bases in columns \d+-\d+ .* are not the genome"):
        stage.run(CHRM, copy_of, FLANK, regions=("introns",))
    assert not count_table(copy_of).exists()


def test_the_check_fails_when_one_base_of_the_filtered_cds_alignment_differs(copy_of):
    change_filtered(copy_of, "cds", one_base("Chimpanzee"))
    with pytest.raises(bk.BlocksError, match=r"no table written: cds: the blocks of .* Chimpanzee differs at column 40 of the file"):
        stage.run(CHRM, copy_of, FLANK, regions=("cds",))
    assert not count_table(copy_of).exists()


def test_the_check_fails_when_the_alignment_is_not_as_long_as_its_alnstat_file_or_its_stretches_say(copy_of):
    # the filtered file without its last 30 columns: its alnstat file still says the length of before
    change_filtered(copy_of, "utr5", lambda name, seq: seq[:-30])
    with pytest.raises(bk.BlocksError, match=r"no table written: utr5: .* holds \d+ columns, its alnstat file says \d+"):
        stage.run(CHRM, copy_of, FLANK, regions=("utr5",))
    assert not count_table(copy_of).exists()
    # the alnstat file written again with it: the stretches table is of a longer alignment
    change_filtered(copy_of, "utr5", lambda name, seq: seq, alnstat=True)
    with pytest.raises(bk.BlocksError, match=r"the stretches hold \d+ columns, the filtered alignment holds \d+"):
        stage.run(CHRM, copy_of, FLANK, regions=("utr5",))
    # and of a shorter one
    change_filtered(copy_of, "utr3", lambda name, seq: seq + "ACGTAC", alnstat=True)
    with pytest.raises(bk.BlocksError, match=r"the stretches hold \d+ columns, the filtered alignment holds \d+"):
        stage.run(CHRM, copy_of, FLANK, regions=("utr3",))
    # three sequences that are not of one length
    change_filtered(copy_of, "introns", lambda name, seq: seq[:-3] if name == "Orangutan" else seq)
    with pytest.raises(bk.BlocksError, match="the three sequences have different lengths"):
        stage.run(CHRM, copy_of, FLANK, regions=("introns",))
    assert not count_table(copy_of).exists()


def test_the_check_fails_when_the_stretches_are_placed_one_base_off(copy_of):
    def shifted(rows):
        return [[fragment, strand, int(start) + 1, int(stop) + 1, a, b] for fragment, strand, start, stop, a, b in rows]

    change_stretches(copy_of, "distalIG", shifted)
    with pytest.raises(bk.BlocksError, match=r"no table written: distalIG: .* are not the genome at \d+-\d+ \(strand -?1\)"):
        stage.run(CHRM, copy_of, FLANK, regions=("distalIG",))
    assert not count_table(copy_of).exists()


def test_the_check_fails_when_a_stretch_is_given_the_other_strand(copy_of):
    def flipped(rows):
        return [[fragment, -int(strand), *rest] for fragment, strand, *rest in rows]

    change_stretches(copy_of, "intergenic_RNA", flipped)
    with pytest.raises(bk.BlocksError, match="no table written: intergenic_RNA: .* are not the genome"):
        stage.run(CHRM, copy_of, FLANK, regions=("intergenic_RNA",))


def test_a_stretch_without_coordinates_stops_the_chromosome(copy_of):
    # what stage 3 writes for a fragment whose Human record it could not place
    def unplaced(rows):
        first = rows[0][0]
        return [[fragment, "", "", "", a, b] if fragment == first else [fragment, strand, start, stop, a, b]
                for fragment, strand, start, stop, a, b in rows]

    change_stretches(copy_of, "utr3", unplaced)
    with pytest.raises(bk.BlocksError, match="chromosome 22: no table written: .*line 2: the stretch of .* has no coordinates"):
        stage.run(CHRM, copy_of, FLANK, regions=TESTED)
    assert not count_table(copy_of).exists()


def test_a_stretches_table_of_another_alignment_is_refused(copy_of):
    # the table of utr3 beside the alignment of utr5: other columns, other bases
    utr3 = regions.stretches_csv(copy_of, "utr3", CHRM, "trinuc", FLANK)
    regions.stretches_csv(copy_of, "utr5", CHRM, "trinuc", FLANK).write_text(utr3.read_text())
    with pytest.raises(bk.BlocksError, match="no table written"):
        stage.run(CHRM, copy_of, FLANK, regions=("utr5",))
    # and a table that leaves out its last row
    change_stretches(copy_of, "introns", lambda rows: rows[:-1])
    with pytest.raises(bk.BlocksError, match="the stretches hold"):
        stage.run(CHRM, copy_of, FLANK, regions=("introns",))


def test_missing_files_are_named(reference, copy_of):
    root, _ = reference
    with pytest.raises(FileNotFoundError, match="trinucleotide_filtered_gapflank_6bpomitted.fa is missing"):
        stage.run(CHRM, root, FLANK, regions=("proximal5IG",))
    regions.stretches_csv(copy_of, "utr5", CHRM, "trinuc", FLANK).unlink()
    with pytest.raises(FileNotFoundError, match=r"trinucleotide_filtered_stretches_gapflank_6bpomitted.csv is missing: stage 3 writes it .*ud filter-noncds --chrm 22 --submodel trinuc --gap-flank 6"):
        stage.run(CHRM, copy_of, FLANK, regions=("utr5",))
    regions.alnstat_path(copy_of, "utr3", CHRM, "trinuc", FLANK).unlink()
    with pytest.raises(FileNotFoundError, match="trinucleotide_filtered_alnstat_gapflank_6bpomitted.txt is missing"):
        stage.run(CHRM, copy_of, FLANK, regions=("utr3",))
    assert not count_table(copy_of).exists()


def test_the_count_table_says_which_alignments_it_was_counted_on(copy_of):
    """``ud mutability`` refuses a count table when an alignment has been written again since (``aln_length``)."""
    import pandas as pd

    from estimating_ud.by_chromosome import mutability

    spec = mutability.sites_of("sitesin_trinucmodel", FLANK)
    assert spec.counts_csv(copy_of, CHRM) == count_table(copy_of)
    counts = pd.read_csv(count_table(copy_of), dtype={"Chromosome": str}).set_index("Region")
    mutability.check_counted_alignments(copy_of, CHRM, counts, spec, count_table(copy_of))
    # cds counted fewer positions than its alignment holds (the decision 19 gene); every other region all of them
    assert counts.loc["cds", "length"] < counts.loc["cds", "aln_length"]
    assert (counts.drop(index="cds")["length"] == counts.drop(index="cds")["aln_length"]).all()

    for region in ("introns", "cds"):
        path = regions.alnstat_path(copy_of, region, CHRM, "trinuc", FLANK)
        length = regions.read_alnstat(path)
        regions.write_alnstat(path, length + 3)  # stage 3, or stage 1, wrote the alignment again
        with pytest.raises(ValueError, match=rf"{region}: counted on an alignment of {length} columns, but .* says {length + 3}.*run ud triplets-sitesin-trinucmodel --gap-flank 6 --chrm 22 again"):
            mutability.check_counted_alignments(copy_of, CHRM, counts, spec, count_table(copy_of))
        regions.write_alnstat(path, length)
    # a non-cds row that did not count every column of its alignment
    short = counts.copy()
    short.loc["utr5", "length"] -= 3
    with pytest.raises(ValueError, match="utr5: .* positions counted of an alignment of"):
        mutability.check_counted_alignments(copy_of, CHRM, short, spec, count_table(copy_of))
    with pytest.raises(ValueError, match="has no aln_length column"):
        mutability.check_counted_alignments(copy_of, CHRM, counts.drop(columns="aln_length"), spec, count_table(copy_of))
    regions.alnstat_path(copy_of, "distalIG", CHRM, "trinuc", FLANK).unlink()
    with pytest.raises(FileNotFoundError, match="trinucleotide_filtered_alnstat_gapflank_6bpomitted.txt is missing"):
        mutability.check_counted_alignments(copy_of, CHRM, counts, spec, count_table(copy_of))


def test_cli_writes_the_table_and_the_report(reference):
    from estimating_ud.cli import main

    root, _ = reference
    # the made-up root holds six of the nine regions: the command, which always takes all nine, stops
    result = CliRunner().invoke(main, ["triplets-sitesin-trinucmodel", "--chrm", CHRM, "--data-root", str(root)])
    assert result.exit_code != 0 and isinstance(result.exception, FileNotFoundError)

    import functools

    all_regions = stage.run
    try:
        stage.run = functools.partial(all_regions, regions=TESTED)
        result = CliRunner().invoke(main, ["triplets-sitesin-trinucmodel", "--chrm", CHRM, "--data-root", str(root)])
    finally:
        stage.run = all_regions
    assert result.exit_code == 0, result.output
    lines = result.output.splitlines()
    assert lines[-1] == str(root / COUNT_FOLDER / f"chrm{CHRM}.csv")
    assert any(line.startswith("cds: D left out") for line in lines)
