"""Tests of ``ud triplets-sitesin-trinucmodel`` on a made-up chromosome (docs/human_seqtodo_plan.md, chunk 6).

The raw fragments are written here. The filtered cds alignment they are compared with is written by
the real stage 1; those of the other regions by the filter stage 3 used until 2026-12-15
(``omit_degenerates`` on the whole fragment), which :func:`filter_without_a_flank` runs here: the
command still reads the alignments of that filter (docs/todo.md), and stage 3 no longer writes
them. What the stage must count is worked out a second way, base by base: a
position is in a piece with its neighbour when both are kept by the filter, lie in the same block,
are next to each other on the genome and are read in the same direction; the trinucleotides of a
piece are then read off the chromosome itself.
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
from estimating_ud import apps
from estimating_ud.stages import _common, align_cds
from estimating_ud.stages import triplets_sitesin_trinucmodel as stage

CHRM = "22"
LENGTH = 5000
STOPS = ("TAA", "TAG", "TGA")
SENSE = [a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT" if a + b + c not in STOPS]
TESTED = ("cds", "utr5", "utr3", "introns", "distalIG")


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
    """The raw folders of cds and four other regions on chromosome 22."""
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


def filter_without_a_flank(root, region):
    """``trinucleotide_filtered.fa`` of a non-cds region as stage 3 wrote it until 2026-12-15."""
    from cogent3 import get_app

    app = get_app("load_aligned", moltype="dna") + apps.renamer_noncds_aligned() + _common.omit_degenerates("trinuc")
    alns = _common.concat_completed(app, _common.open_fasta_store(regions.raw_dir(root, region, CHRM)))
    file_out = regions.filtered_fasta(root, region, CHRM, "trinuc")
    file_out.parent.mkdir(parents=True, exist_ok=True)
    alns.write(str(file_out))
    regions.write_alnstat(regions.alnstat_path(root, region, CHRM, "trinuc"), len(alns))


def filter_with_the_pipeline(root):
    """``trinucleotide_filtered.fa`` of every tested region: stage 1, and the earlier filter of stage 3."""
    align_cds.run(CHRM, "trinuc", root)
    for region in TESTED:
        if region != "cds":
            filter_without_a_flank(root, region)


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


def kept_bases_of_fragment(records, separator):
    """[(block number, Human base number)] of the columns the filter keeps, or None if the fragment is dropped."""
    seqs = collections.defaultdict(list)
    for name, seq in records:
        seqs[name.split(separator)[0]].append(seq)
    species = ("homo_sapiens", "pan_troglodytes", "pongo_abelii")
    if any(len(seqs[s]) != 1 for s in species):
        return None
    human, chimp, orang = (seqs[s][0] for s in species)
    kept, block, base, in_block = [], 0, 0, False
    for column in range(0, len(human) - len(human) % 3, 3):
        good = all(c in "ACGT" for seq in (human, chimp, orang) for c in seq[column:column + 3])
        if good:
            if not in_block:
                block += 1
            kept += [(block, base + i) for i in range(3)]
        in_block = good
        base += sum(c != "-" for c in human[column:column + 3])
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
        kept = kept_bases_of_fragment(records, ":")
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
    return int(row[2]), int(row[3]), int(row[4]), {name: int(n) for name, n in zip(header[6:], row[6:]) if int(n)}


# ---- the stage


def test_path_helpers(tmp_path):
    assert regions.human_triplets_sitesin_trinucmodel_csv(tmp_path, "7") == tmp_path / "human_triplets_sitesin_trinucmodel" / "chrm7.csv"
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
    for region in TESTED:
        assert regions.filtered_fasta(root, region, CHRM, "trinuc").is_file()


def test_run_counts_the_blocks_of_every_region(reference):
    root, sequence = reference
    lines = []
    path = stage.run(CHRM, root, regions=TESTED, report=lines.append)
    assert path == root / "human_triplets_sitesin_trinucmodel" / f"chrm{CHRM}.csv"
    header, rows = read_table(path)
    assert header[:6] == ["Region", "Chromosome", "n_fragments", "n_blocks", "length", "n_triplets"]
    assert header[6:] == list(tn.TRINUCLEOTIDES) and len(header) == 70
    assert list(rows) == list(TESTED) and {row[1] for row in rows.values()} == {CHRM}

    for region in TESTED[1:]:
        n_fragments, n_blocks, length, table, positions = by_hand(root, sequence, region)
        assert row_as_counts(header, rows[region]) == (n_fragments, n_blocks, length, table), region
        assert int(rows[region][5]) == sum(table.values())
        # the length is that of the filtered alignment the constraint is fitted on
        assert length == regions.read_alnstat(regions.alnstat_path(root, region, CHRM, "trinuc")), region
        distinct = len(set(positions))
        assert f"{distinct} distinct positions" in next(line for line in lines if line.startswith(f"{region}: ") and "blocks" in line)

    # what each region was built to show
    assert int(rows["utr5"][2]) == 3 and int(rows["utr3"][2]) == 4
    assert int(rows["introns"][2]) == 2  # two of the four intron fragments are not one-to-one
    assert "introns: 4 fragments, 2 one-to-one, 2 with a block" in lines
    # the two distalIG fragments both hold 3650-3700: counted twice (decision 13), and reported
    distal = next(line for line in lines if line.startswith("distalIG: ") and "blocks" in line)
    assert "held by more than one block" in distal and " 0 held" not in distal
    assert next(line for line in lines if line.startswith("utr5: ") and "blocks" in line).count(" 0 held by more than one block") == 1


def test_utr_blocks_are_cut_where_the_strand_changes(reference):
    root, sequence = reference
    _, _, _, _, positions = by_hand(root, sequence, "utr3")
    # the fragment over 2850-3100 holds kept bases on both sides of 2950 and of 3000, so it was cut there
    assert {2949, 2950, 2999, 3000} <= set(positions)
    path = stage.run(CHRM, root, regions=("utr3",))
    header, rows = read_table(path)
    n_fragments, n_blocks, length, table, _ = by_hand(root, sequence, "utr3")
    assert row_as_counts(header, rows["utr3"]) == (n_fragments, n_blocks, length, table)
    # reading everything on the strand of its record instead gives other trinucleotides
    counts = bk.RegionBlocks()
    for fragment_path in sorted(regions.raw_dir(root, "utr3", CHRM).glob("*.fa")):
        found = bk.one_to_one(bk.read_fasta(fragment_path), ":")
        seqs = [found[name][1] for name in bk.NAMES]
        counts.add(bk.noncds_pieces(seqs[0], bk.parse_record_name(found["Human"][0]), bk.good_triplet_blocks(seqs)))
    assert counts.length == length and counts.n_blocks < n_blocks
    assert tn.table_as_dict(counts.table) != table


def test_cds_is_aligned_again_cut_at_exon_junctions_and_decision_19_genes_are_left_out(reference):
    root, sequence = reference
    lines = []
    path = stage.run(CHRM, root, regions=("cds",), report=lines.append)
    header, rows = read_table(path)
    n_fragments, n_blocks, length, table, left_out = cds_by_hand(root, sequence)
    assert row_as_counts(header, rows["cds"]) == (n_fragments, n_blocks, length, table)
    assert n_fragments == 4  # P, M, Q and R; TWO and LONE are not one-to-one, D is left out
    assert "cds: 7 genes, 5 aligned, 4 counted" in lines
    # D entered the comparison with the filtered file and was then left out: the cds length is below
    # that of the filtered alignment by exactly its bases
    assert left_out > 0
    assert length + left_out == regions.read_alnstat(regions.alnstat_path(root, "cds", CHRM, "trinuc"))
    assert any(line.startswith("cds: D left out (decision 19): Human coding length 62") and f"{left_out} bases" in line for line in lines)
    assert int(rows["cds"][5]) == sum(table.values())
    # the junctions of M fall inside a codon, so some pieces are not multiples of three
    counts = bk.RegionBlocks()
    aligned = align_cds.gene_alignment_app()(str(regions.raw_dir(root, "cds", CHRM) / "M.fa")).to_dict()
    blocks = bk.good_triplet_blocks([aligned[name] for name in bk.NAMES])
    pieces = bk.cds_pieces(aligned["Human"], BY_ID["M"], blocks)
    assert any(len(codes) % 3 for _, codes in pieces) and len(pieces) > len(blocks)
    assert {2050, 1950, 1800, 1699} <= {p for (start, stop), _ in pieces for p in (start, stop - 1)}  # cut at the exon ends


def test_a_cds_gene_that_is_not_the_annotated_one_stops_the_stage(monkeypatch, made_up, tmp_path):
    root, sequence = made_up
    moved = [g if g.stable_id != "Q" else gene("Q", 1, [(2600, 3000)], [(2703, 2853)]) for g in GENES]
    monkeypatch.setattr(stage, "load_reference", lambda data_root, chrm: stage.Reference(moved, tn.encode(sequence)))
    monkeypatch.setattr(stage, "human_triplets_sitesin_trinucmodel_csv", lambda data_root, chrm: tmp_path / "out.csv")
    with pytest.raises(bk.BlocksError, match=r"chromosome 22: no table written: cds: the exon junctions of these genes cannot be placed: Q \(its Human record"):
        stage.run(CHRM, root, regions=("cds", "utr5"))
    assert not (tmp_path / "out.csv").exists()

    without = [g for g in GENES if g.stable_id != "R"]
    monkeypatch.setattr(stage, "load_reference", lambda data_root, chrm: stage.Reference(without, tn.encode(sequence)))
    with pytest.raises(bk.BlocksError, match=r"R \(not a protein-coding gene of chromosome 22"):
        stage.run(CHRM, root, regions=("cds",))
    assert not (tmp_path / "out.csv").exists()


@pytest.fixture
def copy_of(reference, tmp_path):
    """A copy of the made-up data root that a test may spoil."""
    import shutil

    root, sequence = reference
    copy = tmp_path / "root"
    shutil.copytree(root, copy)
    return copy


def change_filtered(root, region, change):
    path = regions.filtered_fasta(root, region, CHRM, "trinuc")
    records = dict(bk.read_fasta(path))
    records = {name: change(name, seq.decode()) for name, seq in records.items()}
    write_fasta(path, records.items())


@pytest.mark.parametrize("region", ["introns", "cds"])
def test_the_check_fails_when_one_base_of_the_filtered_file_differs(copy_of, region):
    def one_base(name, seq):
        if name != "Chimpanzee":
            return seq
        return seq[:40] + ("A" if seq[40] != "A" else "C") + seq[41:]

    change_filtered(copy_of, region, one_base)
    # the copy holds the table of an earlier run: it must not survive a run that stops
    assert regions.human_triplets_sitesin_trinucmodel_csv(copy_of, CHRM).exists()
    with pytest.raises(bk.BlocksError, match=rf"no table written: {region}: the blocks of .* Chimpanzee differs at column 40 of the file"):
        stage.run(CHRM, copy_of, regions=(region,))
    assert not regions.human_triplets_sitesin_trinucmodel_csv(copy_of, CHRM).exists()


def test_the_check_fails_when_a_fragment_is_missing_from_the_filtered_file(copy_of):
    # the filtered file without its last 30 columns: the blocks hold more than the file
    change_filtered(copy_of, "utr5", lambda name, seq: seq[:-30])
    with pytest.raises(bk.BlocksError, match="no table written: utr5: .*the file ends after"):
        stage.run(CHRM, copy_of, regions=("utr5",))
    assert not regions.human_triplets_sitesin_trinucmodel_csv(copy_of, CHRM).exists()


def test_the_check_fails_when_the_filtered_file_holds_more_than_the_blocks(copy_of):
    change_filtered(copy_of, "utr5", lambda name, seq: seq + "ACGTAC")
    with pytest.raises(bk.BlocksError, match=r"utr5: the blocks hold \d+ columns, .* holds \d+"):
        stage.run(CHRM, copy_of, regions=("utr5",))
    # and when the alnstat file disagrees with the fasta
    with pytest.raises(bk.BlocksError):
        path = regions.alnstat_path(copy_of, "utr3", CHRM, "trinuc")
        regions.write_alnstat(path, regions.read_alnstat(path) + 3)
        stage.run(CHRM, copy_of, regions=("utr3",))


def test_a_missing_filtered_file_is_named(reference, tmp_path, monkeypatch):
    root, _ = reference
    with pytest.raises(FileNotFoundError, match="trinucleotide_filtered.fa is missing"):
        stage.run(CHRM, root, regions=("proximal5IG",))


def test_cli_writes_the_table_and_the_report(reference):
    from estimating_ud.cli import main

    root, _ = reference
    # the made-up root holds five of the eight regions: the command, which always takes all eight, stops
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
    assert lines[-1] == str(root / "human_triplets_sitesin_trinucmodel" / f"chrm{CHRM}.csv")
    assert any(line.startswith("cds: D left out") for line in lines)
