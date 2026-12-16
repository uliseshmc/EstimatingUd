"""Tests of the blocks per genomic region (synthetic annotation, answers worked by hand)."""

import io
import random
from types import SimpleNamespace

import pytest

from estimating_ud import genic_coords as gc
from estimating_ud import intergenic_coords as ic
from estimating_ud import rna_coords as rc
from estimating_ud import triplet_coords as tc

B = tc.Block
LINE, SIMPLE, DUST = "Type I Transposons/LINE", "Simple repeats", "Dust"


def gene(name, strand, exons, cds, seqid="22"):
    return gc.Gene(stable_id=name, seqid=seqid, start=min(s for s, _ in exons), stop=max(e for _, e in exons),
                   strand=strand, exons=tuple(exons), cds=tuple(cds))


def positions(intervals):
    return {p for interval in intervals for p in range(interval[0], interval[1])}


# One made-up chromosome of 8,000 bases, worked by hand for a proximal distance of 300.
#   P + 1000-2000  exons 1000-1200 1400-1600 1800-2000, cds 1100-1200 1400-1600 1800-1900
#   M - 5000-6000  exons 5000-5200 5400-5600 5800-6000, cds 5100-5200 5400-5600 5800-5900
#   Q + 6500-7000  one exon, cds 6600-6900          } overlap: one gene span 6500-7400, and
#   R - 6800-7400  one exon, cds 6850-7300          } 6850-6900 is cds of both strands
#   gap    0-1000  before P(+)                 -> distal 0-700, proximal 5' 700-1000
#   gap 2000-5000  after P(+), before M(-)     -> proximal 3' 2000-2300, distal, proximal 3' 4700-5000
#   gap 6000-6500  after M(-), before Q(+)     -> all proximal 5' (500 bases, divergent)
#   gap 7400-8000  after R(-), chromosome end  -> proximal 5' 7400-7700, distal 7700-8000
# Repeats. The focal list holds LINE; the list of the UTRs and intergenic regions LINE and Simple
# repeats; the list of the introns those two and Dust.
#   LINE   1150-1250  crosses cds | intron            2250-2400  crosses proximal 3' | distal
#          7350-7450  crosses 5' UTR of R | proximal 5'
#   Simple 1050-1080  in the 5' UTR of P   3000-3100  distal   5250-5300  in an intron of M
#   Dust   1085-1090  in the 5' UTR of P   1300-1320  in an intron of P   4000-4050  distal
# RNA genes and pseudogenes (OTHER_GENES). The RNA list masks an RNA gene from its start to its
# stop in the three intergenic regions; outside the protein-coding genes it is intergenic RNA.
#   SN snRNA   + 1650-1750  inside an intron of P: stays intron
#   S  snoRNA  - 2350-2500  starts under the LINE at 2250-2400, which stays intergenicAR
#   L  lncRNA  + 3050-3900  exons 3050-3300 3700-3900 and a second transcript 3050-3200; the intron
#                           is RNA too; starts inside the Simple repeat at 3000-3100
#   PS pseudogene 3400-3450 its exon lies in the intron of L: cut out of the RNA class, in no class
#   PG pseudogene 4200-4250 outside every RNA gene: stays distal
#   MI miRNA   - 4800-4880  in a proximal 3' window
#   AS lncRNA  + 5900-6100  crosses the end of M: only 6000-6100 is intergenic
LENGTH, DISTANCE = 8000, 300
GENES = [
    gene("P", 1, [(1000, 1200), (1400, 1600), (1800, 2000)], [(1100, 1200), (1400, 1600), (1800, 1900)]),
    gene("M", -1, [(5000, 5200), (5400, 5600), (5800, 6000)], [(5100, 5200), (5400, 5600), (5800, 5900)]),
    gene("Q", 1, [(6500, 7000)], [(6600, 6900)]),
    gene("R", -1, [(6800, 7400)], [(6850, 7300)]),
]
REPEAT_ROWS = [
    (LINE, 1150, 1250), (LINE, 2250, 2400), (LINE, 7350, 7450),
    (SIMPLE, 1050, 1080), (SIMPLE, 3000, 3100), (SIMPLE, 5250, 5300),
    (DUST, 1085, 1090), (DUST, 1300, 1320), (DUST, 4000, 4050),
]
# (name, biotype, strand, the exons of each transcript)
OTHER_GENES = [
    ("SN", "snRNA", 1, [[(1650, 1750)]]),
    ("S", "snoRNA", -1, [[(2350, 2500)]]),
    ("L", "lncRNA", 1, [[(3050, 3300), (3700, 3900)], [(3050, 3200)]]),
    ("PS", "processed_pseudogene", 1, [[(3400, 3450)]]),
    ("PG", "processed_pseudogene", -1, [[(4200, 4250)]]),
    ("MI", "miRNA", -1, [[(4800, 4880)]]),
    ("AS", "lncRNA", 1, [[(5900, 6100)]]),
]
BIOTYPES = ("protein_coding", *rc.RNA_BIOTYPES, "processed_pseudogene")  # the gene biotypes of the install
# the RNA genes above, worked by hand: their spans, the part outside the protein-coding genes
# without the exon of PS, and that exon
RNA = tc.RnaMask(
    gene_spans=[(1650, 1750), (2350, 2500), (3050, 3900), (4800, 4880), (5900, 6100)],
    intergenic_rna=[(2350, 2500), (3050, 3400), (3450, 3900), (4800, 4880), (6000, 6100)],
    removed=[(3400, 3450)],
)
NO_RNA = tc.RnaMask([], [], [])
LISTS = {
    tc.ALL_REPEATS: [LINE, SIMPLE],
    # lincRNA and Y_RNA are biotypes of the other species: in this install they are looked up among the repeats
    tc.RNA_AND_REPEATS: [*rc.RNA_BIOTYPES, "lincRNA", "Y_RNA", LINE, SIMPLE],
    tc.EXONS_AND_REPEATS: ["mrna", "cds", LINE, SIMPLE, DUST],
    tc.FOCAL_REPEATS: [LINE],
}


def repeats_of(lists=LISTS, rows=REPEAT_ROWS):
    return {filename: gc.merge((start, stop) for kind, start, stop in rows if kind in names)
            for filename, names in lists.items()}


EXPECTED = {
    # the LINE at 1150-1250 does not cut the cds: cds was extracted without masking
    "cds": [B(1100, 1200, 1), B(1400, 1600, 1), B(1800, 1900, 1), B(5100, 5200, -1), B(5400, 5600, -1),
            B(5800, 5900, -1), B(6600, 6850, 1), B(6850, 6900, 0), B(6900, 7300, -1)],
    # the Dust at 1085-1090 stays: Dust is not in the list of the UTRs here
    "utr5": [B(1000, 1050, 1), B(1080, 1100, 1), B(5900, 6000, -1), B(6500, 6600, 1), B(7300, 7350, -1)],
    # the 3' UTRs of Q (6900-7000) and R (6800-6850) are cds of the other gene
    "utr3": [B(1900, 2000, 1), B(5000, 5100, -1)],
    "introns": [B(1250, 1300), B(1320, 1400), B(1600, 1800), B(5200, 5250), B(5300, 5400), B(5600, 5800)],
    "intronsAR": [B(1200, 1250)],  # only the intron part of the LINE, not its part in the cds
    "proximal5IG": [B(700, 1000), B(6100, 6500), B(7450, 7700)],  # 6000-6100 is AS
    "proximal3IG": [B(2000, 2250), B(4700, 4800), B(4880, 5000)],  # cut by MI
    # S and L are gone; the Dust at 4000-4050 and the pseudogene PG at 4200-4250 stay
    "distalIG": [B(0, 700), B(2500, 3000), B(3900, 4700), B(7700, 8000)],
    # S without its part under the LINE, L without its part under the Simple repeat and without the
    # exon of PS (its intron is in, and so is the Unknown repeat at 3500-3600, a type in no list), MI,
    # and the part of AS outside M
    "intergenic_RNA": [B(2400, 2500), B(3100, 3400), B(3450, 3900), B(4800, 4880), B(6000, 6100)],
    "intergenicAR": [B(2250, 2400), B(7400, 7450)],  # the LINE keeps the start of S
    # repeats that are not focal, the part of a focal repeat inside a UTR, and the exon of PS
    "other": [B(1050, 1080), B(1300, 1320), B(3000, 3100), B(3400, 3450), B(5250, 5300), B(7350, 7400)],
}


# ---- the list files and the repeats


def write_lists(folder, lists=LISTS):
    for filename, names in lists.items():
        (folder / filename).write_text("".join(f"{name}\n" for name in names))
    return folder


def test_read_mask_list_reads_as_eti_does(tmp_path):
    path = tmp_path / "list.txt"
    path.write_text("mrna\n  Type I Transposons/LINE \nDust")
    assert tc.read_mask_list(path) == ["mrna", "Type I Transposons/LINE", "Dust"]
    path.write_text("Dust\n\nLTRs\n")
    with pytest.raises(ValueError, match="empty line"):
        tc.read_mask_list(path)
    path.write_text("")
    with pytest.raises(ValueError, match="is empty"):
        tc.read_mask_list(path)


def test_split_mask_names_follows_the_rule_of_eti():
    pytest.importorskip("ensembl_tui")
    names = ["mrna", "cds", "CDS", LINE, "lncRNA", "Dust"]
    assert tc.split_mask_names(names, gene_biotypes=["protein_coding", "lncRNA"]) == (
        ["mrna", "cds", "CDS", "lncRNA"], [LINE, "Dust"])
    assert tc.split_mask_names(names) == (["mrna", "cds", "CDS"], [LINE, "lncRNA", "Dust"])


def repeat_connection(rows=REPEAT_ROWS, conn=None):
    """A duckdb connection holding ``repeat_view`` with the columns eti gives it."""
    duckdb = pytest.importorskip("duckdb")
    pytest.importorskip("ensembl_tui")
    conn = conn or duckdb.connect(":memory:")
    conn.sql("CREATE TABLE repeat_view (repeat_type TEXT, seqid TEXT, coord_system_name TEXT, repeat_class TEXT, "
             "repeat_name TEXT, start INTEGER, stop INTEGER, strand TINYINT)")
    full = [(kind, "22", start, stop) for kind, start, stop in rows]
    full += [(LINE, "21", 0, 8000), ("Unknown", "22", 3500, 3600)]  # another chromosome; a type in no list
    conn.executemany("INSERT INTO repeat_view VALUES (?, ?, 'chromosome', 'class', 'name', ?, ?, 1)", full)
    return conn


def test_repeat_intervals_selects_by_chromosome_and_type_and_merges():
    conn = repeat_connection([(LINE, 100, 200), (LINE, 150, 260), (LINE, 260, 300), (SIMPLE, 280, 400), (DUST, 500, 600)])
    assert tc.repeat_intervals(conn, "22", [LINE]) == [(100, 300)]
    assert tc.repeat_intervals(conn, 22, [LINE, SIMPLE]) == [(100, 400)]
    assert tc.repeat_intervals(conn, "22", [LINE, DUST]) == [(100, 300), (500, 600)]
    assert tc.repeat_intervals(conn, "21", [LINE]) == [(0, 8000)]
    assert tc.repeat_intervals(conn, "22", []) == [] == tc.repeat_intervals(conn, "1", [LINE])


def test_repeat_intervals_matches_names_as_eti_does():
    """eti selects repeats whose type contains the name, ignoring case."""
    conn = repeat_connection([(LINE, 100, 200), ("Type I Transposons/SINE", 300, 400), ("Type II Transposons", 500, 600)])
    assert tc.repeat_intervals(conn, "22", ["Type I Transposons"]) == [(100, 200), (300, 400)]
    assert tc.repeat_intervals(conn, "22", ["transposons"]) == [(100, 200), (300, 400), (500, 600)]
    assert tc.repeat_intervals(conn, "22", ["line"]) == [(100, 200)]


def test_load_repeats_reads_each_region_s_own_list(tmp_path):
    got = tc.load_repeats(repeat_connection(), "22", write_lists(tmp_path), gene_biotypes=BIOTYPES)
    assert got == repeats_of() and tuple(got) == tc.MASK_LISTS
    assert (1300, 1320) in got[tc.EXONS_AND_REPEATS] and (1300, 1320) not in got[tc.ALL_REPEATS]  # Dust
    assert got[tc.FOCAL_REPEATS] == [(1150, 1250), (2250, 2400), (7350, 7450)]
    # the RNA names select no repeat, lincRNA and Y_RNA included, which are looked up among the repeats
    assert got[tc.RNA_AND_REPEATS] == got[tc.ALL_REPEATS]
    # cds and mrna are matched without their case, as eti matches them
    write_lists(tmp_path, {**LISTS, tc.EXONS_AND_REPEATS: ["mRNA", "CDS", LINE, SIMPLE, DUST]})
    assert tc.load_repeats(repeat_connection(), "22", tmp_path, gene_biotypes=BIOTYPES) == got


def test_gene_span_intervals_selects_by_chromosome_and_exact_biotype():
    duckdb = pytest.importorskip("duckdb")
    pytest.importorskip("ensembl_tui")
    conn = duckdb.connect(":memory:")
    conn.sql("CREATE TABLE gene_attr (stable_id TEXT, biotype TEXT, seqid TEXT, start INTEGER, stop INTEGER, strand TINYINT)")
    conn.executemany("INSERT INTO gene_attr VALUES (?, ?, ?, ?, ?, ?)", [
        ("A", "lncRNA", "22", 100, 300, 1), ("B", "lncRNA", "22", 250, 400, -1), ("C", "miRNA", "22", 600, 680, -1),
        ("D", "snRNA", "22", 700, 800, 1), ("E", "sRNA", "22", 900, 950, 1),  # snRNA is not selected by sRNA
        ("F", "rRNA_pseudogene", "22", 1000, 1100, 1), ("G", "lncRNA", "21", 0, 5000, 1),
    ])
    assert tc.gene_span_intervals(conn, "22", ["lncRNA"]) == [(100, 400)]  # the whole genes, merged
    assert tc.gene_span_intervals(conn, 22, ["lncRNA", "miRNA"]) == [(100, 400), (600, 680)]
    assert tc.gene_span_intervals(conn, "22", ["sRNA"]) == [(900, 950)]
    assert tc.gene_span_intervals(conn, "22", ["rRNA", "lncrna"]) == []  # no part of a name, and the case counts
    assert tc.gene_span_intervals(conn, "21", ["lncRNA"]) == [(0, 5000)]
    assert tc.gene_span_intervals(conn, "22", []) == []


@pytest.mark.parametrize(
    ("filename", "names"),
    [
        (tc.EXONS_AND_REPEATS, ["cds", LINE]),  # mrna missing: UTR exons would not have been masked
        (tc.EXONS_AND_REPEATS, [LINE, SIMPLE]),
        (tc.EXONS_AND_REPEATS, ["mrna", "cds", "protein_coding", LINE]),
        (tc.ALL_REPEATS, ["cds", LINE, SIMPLE]),  # the rules of these regions remove no gene feature
        (tc.ALL_REPEATS, ["lncRNA", LINE, SIMPLE]),  # the RNA class itself is extracted without RNA names
        (tc.FOCAL_REPEATS, ["mrna", LINE]),
        (tc.RNA_AND_REPEATS, [LINE, SIMPLE]),
        (tc.RNA_AND_REPEATS, [*rc.RNA_BIOTYPES[1:], LINE, SIMPLE]),  # a biotype of the RNA class is not masked
        (tc.RNA_AND_REPEATS, [*rc.RNA_BIOTYPES, "processed_pseudogene", LINE, SIMPLE]),  # a biotype outside it is
        # lncrna is no gene biotype: eti would look it up among the repeats and leave the lncRNA genes unmasked
        (tc.RNA_AND_REPEATS, [*(name for name in rc.RNA_BIOTYPES if name != "lncRNA"), "lncrna", LINE, SIMPLE]),
    ],
)
def test_load_repeats_refuses_a_list_with_other_gene_names(tmp_path, filename, names):
    write_lists(tmp_path, {**LISTS, filename: names})
    with pytest.raises(ValueError, match=f"{filename} names the gene features"):
        tc.load_repeats(repeat_connection(), "22", tmp_path, gene_biotypes=BIOTYPES)


def test_load_repeats_refuses_an_rna_list_with_other_repeats(tmp_path):
    # Dust (5 + 20 + 50 bases) would be masked in the three intergenic regions and not in the intergenic RNA class
    write_lists(tmp_path, {**LISTS, tc.RNA_AND_REPEATS: [*rc.RNA_BIOTYPES, LINE, SIMPLE, DUST]})
    with pytest.raises(ValueError, match=r"selects other repeats than allAR_1column.txt on chromosome 22 \(75 positions"):
        tc.load_repeats(repeat_connection(), "22", tmp_path, gene_biotypes=BIOTYPES)
    # a biotype of the RNA class that the install does not have is looked up among the repeats
    write_lists(tmp_path)
    with pytest.raises(ValueError, match="names the gene features"):
        tc.load_repeats(repeat_connection(), "22", tmp_path, gene_biotypes=[name for name in BIOTYPES if name != "sRNA"])


# ---- one chromosome


def test_chromosome_worked_by_hand():
    blocks = tc.build_blocks(GENES, LENGTH, repeats_of(), RNA, DISTANCE)
    assert tuple(blocks) == tc.REGIONS and len(tc.REGIONS) == 11
    for region in tc.REGIONS:
        assert blocks[region] == EXPECTED[region], region
    assert sum(block.length for region in blocks.values() for block in region) == LENGTH
    assert tc.region_sizes(blocks)["introns"] == (6, 680) and tc.region_sizes(blocks)["cds"] == (9, 1500)
    assert tc.region_sizes(blocks)["intergenic_RNA"] == (5, 1030)


def test_rna_genes_leave_the_intergenic_regions_and_nothing_else():
    """Against the blocks without RNA genes: the rule of the extraction before 2026-12-14."""
    before = tc.build_blocks(GENES, LENGTH, repeats_of(), NO_RNA, DISTANCE)
    after = tc.build_blocks(GENES, LENGTH, repeats_of(), RNA, DISTANCE)
    assert before["intergenic_RNA"] == [] and before["distalIG"] == [B(0, 700), B(2400, 3000), B(3100, 4700), B(7700, 8000)]
    for region in ("cds", "utr5", "utr3", "introns", "intronsAR", "intergenicAR"):
        assert after[region] == before[region], region
    changed = ("proximal5IG", "proximal3IG", "distalIG", "intergenic_RNA", "other")
    assert gc.merge((b.start, b.stop) for r in changed for b in after[r]) == gc.merge(
        (b.start, b.stop) for r in changed for b in before[r])
    # what left the three regions is the RNA class and the exon cut out of it
    left = positions(b[:2] for r in changed[:3] for b in before[r]) - positions(b[:2] for r in changed[:3] for b in after[r])
    assert left == positions(b[:2] for b in after["intergenic_RNA"]) | set(range(3400, 3450))
    assert positions(b[:2] for b in after["other"]) - positions(b[:2] for b in before["other"]) == set(range(3400, 3450))


@pytest.mark.parametrize(
    "rna",
    [
        RNA._replace(gene_spans=RNA.gene_spans[:-1]),  # AS is in the class and the list does not mask it
        RNA._replace(intergenic_rna=RNA.intergenic_rna[1:]),  # S is masked and is not in the class
        RNA._replace(removed=[]),  # the exon of PS is masked and is nowhere
        RNA._replace(intergenic_rna=[*RNA.intergenic_rna, (5900, 6000)]),  # the class reaches into M
        RNA._replace(removed=[(3350, 3450)]),  # the removed exon is in the table too
    ],
)
def test_rna_genes_that_are_not_the_rna_class_are_refused(rna):
    with pytest.raises(RuntimeError, match="the RNA genes span"):
        tc.build_blocks(GENES, LENGTH, repeats_of(), rna, DISTANCE)


def test_gene_order_does_not_matter():
    assert tc.build_blocks(GENES[::-1], LENGTH, repeats_of(), RNA, DISTANCE) == EXPECTED


def test_cds_of_genes_on_different_strands_stay_separate_blocks():
    cds = tc.build_blocks(GENES, LENGTH, repeats_of(), RNA, DISTANCE)["cds"]
    # 6600-7300 is one stretch of cds, cut where the strand changes
    assert cds[-3:] == [B(6600, 6850, 1), B(6850, 6900, 0), B(6900, 7300, -1)]
    assert tc.strand_sizes({"cds": cds, "utr5": [], "utr3": []})["cds"] == {1: (4, 650), -1: (4, 800), 0: (1, 50)}


def test_utr_shared_by_genes_of_both_strands_has_strand_zero():
    # A + 100-400, cds 200-300: 5' UTR 100-200, 3' UTR 300-400
    # B -   0-150, cds  50-90:  5' UTR  90-150, 3' UTR   0-50   -> 100-150 is 5' UTR of both strands
    genes = [gene("A", 1, [(100, 400)], [(200, 300)]), gene("B", -1, [(0, 150)], [(50, 90)])]
    empty = dict.fromkeys(tc.MASK_LISTS, [])
    blocks = tc.build_blocks(genes, 1000, empty, NO_RNA, 100)
    assert blocks["utr5"] == [B(90, 100, -1), B(100, 150, 0), B(150, 200, 1)]
    assert blocks["utr3"] == [B(0, 50, -1), B(300, 400, 1)]
    assert blocks["cds"] == [B(50, 90, -1), B(200, 300, 1)]
    assert blocks["introns"] == blocks["other"] == []
    assert tc.strand_sizes(blocks)["utr5"] == {1: (1, 50), -1: (1, 10), 0: (1, 50)}
    # a repeat across the strand change is removed from both sides
    blocks = tc.build_blocks(genes, 1000, dict.fromkeys(tc.MASK_LISTS, [(140, 160)]), NO_RNA, 100)
    assert blocks["utr5"] == [B(90, 100, -1), B(100, 140, 0), B(160, 200, 1)]
    assert blocks["other"] == [B(140, 160)]  # a focal repeat inside a UTR is in no region


def test_touching_pieces_of_one_region_are_one_block():
    # two genes of the same strand whose cds touch at 300, and two repeats that touch at 700
    genes = [gene("A", 1, [(200, 300)], [(200, 300)]), gene("B", 1, [(300, 400)], [(300, 400)])]
    repeats = dict.fromkeys(tc.MASK_LISTS, [(600, 700), (700, 750)])
    blocks = tc.build_blocks(genes, 1000, repeats, NO_RNA, 100)
    assert blocks["cds"] == [B(200, 400, 1)]
    assert blocks["intergenicAR"] == [B(600, 750)]
    assert blocks["distalIG"] == [B(0, 100), B(500, 600), B(750, 1000)]


def test_stranded_blocks_refuses_positions_of_no_gene():
    with pytest.raises(RuntimeError, match="no gene of either strand"):
        tc.stranded_blocks([(0, 10)], [(0, 5)], [])


def test_lists_that_put_a_position_in_two_regions_are_refused():
    # a focal repeat that the list of the intergenic regions does not mask would be counted twice
    repeats = {**repeats_of(), tc.RNA_AND_REPEATS: [(1050, 1080)]}
    with pytest.raises(RuntimeError, match="regions share positions"):
        tc.build_blocks(GENES, LENGTH, repeats, RNA, DISTANCE)
    # and so would one the list of the intergenic RNA class does not mask: the start of S, under the LINE
    repeats = {**repeats_of(), tc.ALL_REPEATS: [(1050, 1080)]}
    with pytest.raises(RuntimeError, match=r"regions share positions: \{\('intergenicAR', 'intergenic_RNA'\): 50\}"):
        tc.build_blocks(GENES, LENGTH, repeats, RNA, DISTANCE)


@pytest.mark.parametrize(
    ("change", "message"),
    [
        (lambda blocks: blocks["distalIG"].pop(), "the blocks hold 7700 positions, the chromosome 8000"),
        (lambda blocks: blocks["other"].append(B(7500, 7600)), "regions share positions"),
        (lambda blocks: blocks["introns"].__setitem__(0, B(1250, 1300, 0)), "strand other than"),
        (lambda blocks: blocks["cds"].reverse(), "not sorted"),
        (lambda blocks: blocks["distalIG"].append(B(8000, 8100)), "outside the chromosome"),
        (lambda blocks: blocks["distalIG"].append(B(7900, 7900)), "empty, inverted"),
    ],
)
def test_check_blocks_notices_broken_blocks(change, message):
    blocks = {region: list(region_blocks) for region, region_blocks in EXPECTED.items()}
    tc.check_blocks(blocks, LENGTH)
    change(blocks)
    with pytest.raises(RuntimeError, match=message):
        tc.check_blocks(blocks, LENGTH)


def random_gene(rng, name):
    start = rng.randint(20, 900)
    n_exons = rng.randint(1, 4)
    cuts = sorted(rng.sample(range(start, start + 300), 2 * n_exons))
    exons = [(cuts[2 * i], cuts[2 * i + 1]) for i in range(n_exons)]
    coding = sorted(positions(exons))
    lo, hi = sorted(rng.sample(range(len(coding) + 1), 2))
    cds = gc.merge((p, p + 1) for p in coding[lo:hi]) if rng.random() > 0.15 else []
    return gc.Gene(name, "22", start - rng.randint(0, 20), start + 300 + rng.randint(0, 20), rng.choice((1, -1)),
                   tuple(exons), tuple(cds))


def random_repeats(rng, length, n):
    return gc.merge((s, s + rng.randint(1, 60)) for s in (rng.randrange(0, length - 60) for _ in range(n)))


def intervals_of(found):
    return gc.merge((p, p + 1) for p in sorted(found))


def random_rna(rng, genes, length):
    """(RNA gene spans, exons of other genes) at random, and the RnaMask they give, found one position at a time."""
    spans = gc.merge((s, s + rng.randint(5, 250)) for s in (rng.randrange(0, length - 250) for _ in range(rng.randint(0, 4))))
    other_exons = random_repeats(rng, length, rng.randint(0, 5))
    genic = positions((g.start, g.stop) for g in genes)
    outside = positions(spans) - genic
    return spans, other_exons, tc.RnaMask(spans, intervals_of(outside - positions(other_exons)),
                                          intervals_of(outside & positions(other_exons)))


def reference_blocks(genes, length, distance, repeats, rna_spans=(), other_exons=()):
    """Region and strand of every position, found one position at a time, then cut into blocks.

    ``rna_spans`` are the RNA genes, each from its start to its stop, and ``other_exons`` the exons of
    the genes that are neither protein-coding nor RNA.
    """
    rna, not_rna = positions(rna_spans), positions(other_exons)
    part = gc.build_partition(genes)
    inter = ic.build_intergenic(genes, length, distance)
    genic = {name: positions(intervals) for name, intervals in part.classes().items()}
    intergenic = {name: positions(intervals) for name, intervals in inter.classes().items()}
    masked = {filename: positions(intervals) for filename, intervals in repeats.items()}
    focal = masked[tc.FOCAL_REPEATS]
    from_genes = {
        "cds": [(g.strand, positions(g.cds)) for g in genes],
        "utr5": [(g.strand, positions(gc.gene_parts(g).utr5)) for g in genes],
        "utr3": [(g.strand, positions(gc.gene_parts(g).utr3)) for g in genes],
    }
    labels = []
    for p in range(length):
        region, strand = "other", 1
        if p in genic["cds"]:
            region = "cds"
        elif p in genic["utr5"] or p in genic["utr3"]:
            name = "utr5" if p in genic["utr5"] else "utr3"
            region = "other" if p in masked[tc.MASK_LIST[name]] else name
        elif p in genic["introns"]:
            region = "intronsAR" if p in focal else "other" if p in masked[tc.EXONS_AND_REPEATS] else "introns"
        else:
            for name, here in intergenic.items():
                if p in here:
                    if p in focal:
                        region = "intergenicAR"
                    elif p in rna:  # masked in the three regions; the class is extracted with the list of all repeats
                        region = "other" if p in not_rna or p in masked[tc.ALL_REPEATS] else "intergenic_RNA"
                    else:
                        region = "other" if p in masked[tc.RNA_AND_REPEATS] else f"{name}IG"
        if region in from_genes:
            strands = {s for s, here in from_genes[region] if p in here}
            strand = 0 if len(strands) == 2 else strands.pop()
        labels.append((region, strand))
    blocks = {region: [] for region in tc.REGIONS}
    start = 0
    for p in range(1, length + 1):
        if p == length or labels[p] != labels[start]:
            region, strand = labels[start]
            blocks[region].append(B(start, p, strand))
            start = p
    return blocks


def test_blocks_match_the_position_by_position_rule():
    rng = random.Random(11)
    rna_rng = random.Random(12)  # of its own, so that the genes and repeats are the ones drawn before the RNA genes
    built = zero_strand = with_rna = with_removed = 0
    for _ in range(150):
        length = 1400
        genes = [random_gene(rng, f"G{i}") for i in range(rng.randint(1, 6))]
        focal = random_repeats(rng, length, rng.randint(0, 8))
        simple = random_repeats(rng, length, rng.randint(0, 8))
        dust = random_repeats(rng, length, rng.randint(0, 8))
        repeats = {tc.FOCAL_REPEATS: focal, tc.ALL_REPEATS: gc.merge(focal + simple),
                   tc.RNA_AND_REPEATS: gc.merge(focal + simple), tc.EXONS_AND_REPEATS: gc.merge(focal + simple + dust)}
        rna_spans, other_exons, rna = random_rna(rna_rng, genes, length)
        distance = rng.randrange(1, 120)
        try:
            ic.build_intergenic(genes, length, distance)
        except ValueError:  # genes of both strands end at the edge of a gap: no label, as in ud intergenic-coords
            with pytest.raises(ValueError, match="both strands"):
                tc.build_blocks(genes, length, repeats, rna, distance)
            continue
        built += 1
        blocks = tc.build_blocks(genes, length, repeats, rna, distance)
        assert blocks == reference_blocks(genes, length, distance, repeats, rna_spans, other_exons)
        zero_strand += any(block.strand == 0 for region in tc.STRANDED_REGIONS for block in blocks[region])
        with_rna += bool(blocks["intergenic_RNA"])
        with_removed += bool(rna.removed)
    assert built > 100 and zero_strand > 10  # the strand-0 branch was exercised
    assert with_rna > 80 and with_removed > 30  # and so were the RNA genes and the exons cut out of them


# ---- reading the install


def install(tmp_path, rows=REPEAT_ROWS, lists=LISTS):
    """A stand-in for the annotation of an eti install: the genes and repeats above on chromosome 22."""
    duckdb = pytest.importorskip("duckdb")
    numpy = pytest.importorskip("numpy")

    def blob(spans):
        with io.BytesIO() as out:
            numpy.save(out, numpy.array(spans, dtype=numpy.int32))
            return out.getvalue()

    conn = duckdb.connect(":memory:")
    conn.sql("CREATE TABLE gene_attr (gene_id INTEGER, stable_id TEXT, biotype TEXT, canonical_transcript_id INTEGER, "
             "seqid TEXT, coord_system_name TEXT, start INTEGER, stop INTEGER, strand TINYINT, symbol TEXT, description TEXT)")
    conn.sql("CREATE TABLE transcript_attr (gene_id INTEGER, transcript_id INTEGER, seqid TEXT, coord_system_name TEXT, "
             "start INTEGER, stop INTEGER, strand TINYINT, transcript_spans BLOB, cds_spans BLOB, "
             "transcript_stable_id TEXT, transcript_biotype TEXT, cds_stable_id TEXT)")
    for i, g in enumerate(GENES, 1):
        conn.execute("INSERT INTO gene_attr VALUES (?, ?, 'protein_coding', ?, '22', 'chromosome', ?, ?, ?, NULL, NULL)",
                     (i, g.stable_id, 10 * i, g.start, g.stop, g.strand))
        conn.execute("INSERT INTO transcript_attr VALUES (?, ?, '22', 'chromosome', ?, ?, ?, ?, ?, ?, 'protein_coding', ?)",
                     (i, 10 * i, g.start, g.stop, g.strand, blob(g.exons), blob(g.cds), f"T{i}", f"P{i}"))
    transcript_id = 1000
    for i, (name, biotype, strand, transcripts) in enumerate(OTHER_GENES, 100):
        exons = [exon for transcript in transcripts for exon in transcript]
        start, stop = min(a for a, _ in exons), max(b for _, b in exons)
        conn.execute("INSERT INTO gene_attr VALUES (?, ?, ?, NULL, '22', 'chromosome', ?, ?, ?, NULL, NULL)",
                     (i, name, biotype, start, stop, strand))
        for transcript in transcripts:
            transcript_id += 1
            conn.execute("INSERT INTO transcript_attr VALUES (?, ?, '22', 'chromosome', ?, ?, ?, ?, NULL, ?, ?, NULL)",
                         (i, transcript_id, transcript[0][0], transcript[-1][1], strand, blob(transcript),
                          f"T{transcript_id}", biotype))
    # RNA genes of another chromosome are not masked here
    conn.execute("INSERT INTO gene_attr VALUES (999, 'X1', 'lncRNA', NULL, '21', 'chromosome', 0, 8000, 1, NULL, NULL)")
    repeat_connection(rows, conn)
    write_lists(tmp_path, lists)
    return SimpleNamespace(genes=SimpleNamespace(conn=conn), repeats=SimpleNamespace(conn=conn),
                           biotypes=SimpleNamespace(distinct=BIOTYPES))


def test_load_rna_reads_the_rna_genes_as_worked_by_hand(tmp_path):
    annot = install(tmp_path)
    rna = tc.load_rna(annot.genes.conn, "22", GENES)
    assert rna == RNA and isinstance(rna, tc.RnaMask)
    assert tc.gene_span_intervals(annot.genes.conn, "22", ["processed_pseudogene"]) == [(3400, 3450), (4200, 4250)]


def test_chromosome_blocks_reads_genes_repeats_and_lists(tmp_path):
    blocks = tc.chromosome_blocks(install(tmp_path), "22", LENGTH, tmp_path, DISTANCE)
    assert blocks == EXPECTED


def test_chromosome_blocks_refuses_what_it_cannot_build(tmp_path):
    annot = install(tmp_path)
    with pytest.raises(ValueError, match="no protein-coding genes"):
        tc.chromosome_blocks(annot, "Y", LENGTH, tmp_path, DISTANCE)
    # the focal list holds a type the list of the intergenic regions does not mask
    write_lists(tmp_path, {**LISTS, tc.FOCAL_REPEATS: [LINE, DUST]})
    with pytest.raises(RuntimeError, match="chromosome 22: refusing to return blocks: regions share positions"):
        tc.chromosome_blocks(annot, "22", LENGTH, tmp_path, DISTANCE)
    # an RNA gene with no transcript: the RNA list masks its span, and the RNA class does not hold it
    write_lists(tmp_path)
    annot.genes.conn.execute("INSERT INTO gene_attr VALUES (500, 'NC', 'lncRNA', NULL, '22', 'chromosome', 7750, 7900, 1, NULL, NULL)")
    with pytest.raises(ValueError, match="chromosome 22: refusing to return blocks: 150 positions outside the protein-coding"):
        tc.chromosome_blocks(annot, "22", LENGTH, tmp_path, DISTANCE)


def test_sequence_sizes_come_from_the_store_opened_read_only(tmp_path, monkeypatch):
    h5seqs = pytest.importorskip("cogent3_h5seqs")
    eti_genome = pytest.importorskip("ensembl_tui._genome")
    calls = []

    class Store:
        def get_seq_str(self, seqid):
            return {"22": "NNNACGTNACGTTNN"}[seqid]

    class Config:
        def installed_genome(self, species):
            return tmp_path / species

    def load(path, mode="unset", **kwargs):
        calls.append((path, mode))
        return Store()

    monkeypatch.setattr(h5seqs, "load_seqs_data_unaligned", load)
    sizes_of = tc.open_sequence_sizes(Config(), "homo_sapiens")
    assert sizes_of(22) == (15, 6)
    assert calls == [(tmp_path / "homo_sapiens" / eti_genome.SEQ_STORE_NAME, "r")]


# ---- the report


def test_strand0_lines():
    strands = {"cds": {1: (4, 650), -1: (4, 800), 0: (1, 50)},
               "utr5": {1: (3, 170), -1: (2, 150), 0: (0, 0)},
               "utr3": {1: (0, 0), -1: (0, 0), 0: (0, 0)}}
    assert tc.strand0_lines(strands, 5000) == [
        "strand-0 blocks (genes of both strands overlap in the same region):",
        "  cds: 1 blocks, 50 bases, 3.3333% of cds (1500 bases), 1.000000% of the genome",
        "  utr5: 0 blocks, 0 bases, 0.0000% of utr5 (320 bases), 0.000000% of the genome",
        "  utr3: 0 blocks, 0 bases, 0.0000% of utr3 (0 bases), 0.000000% of the genome",
        "  total: 1 blocks, 50 bases, 1.000000% of the genome (5000 A, C, G and T)",
    ]


def fake_install(monkeypatch, tmp_path):
    annot = install(tmp_path)
    monkeypatch.setattr(tc, "open_install", lambda install: (annot, "homo_sapiens", None))
    monkeypatch.setattr(tc, "open_sequence_sizes", lambda config, genome_name: lambda seqid: (LENGTH, 1000))


def test_run_reports_sizes_and_writes_nothing(tmp_path, monkeypatch):
    fake_install(monkeypatch, tmp_path)
    before = sorted(tmp_path.iterdir())
    lines = []
    summary = tc.run(tmp_path, ["22"], DISTANCE, report=lines.append)
    assert sorted(tmp_path.iterdir()) == before
    assert summary["length"] == LENGTH and summary["unknown"] == 1000
    assert summary["regions"] == {region: (len(blocks), sum(b.length for b in blocks)) for region, blocks in EXPECTED.items()}
    assert sum(bases for _, bases in summary["regions"].values()) == LENGTH
    assert summary["strands"]["cds"] == {1: (4, 650), -1: (4, 800), 0: (1, 50)}
    assert lines[0].startswith("chromosome 22: length 8000, not A/C/G/T 1000, cds 1500 in 9, utr5 320 in 5, ")
    assert lines[1].startswith("total: length 8000, not A/C/G/T 1000, cds 1500 in 9, ")
    assert lines[3] == "  cds: 1 blocks, 50 bases, 3.3333% of cds (1500 bases), 0.714286% of the genome"
    assert lines[-1] == "  total: 1 blocks, 50 bases, 0.714286% of the genome (7000 A, C, G and T)"


def test_main_takes_the_chromosome_and_the_distance(tmp_path, monkeypatch, capsys):
    fake_install(monkeypatch, tmp_path)
    assert tc.main(["--chrm", "22", "--data-root", str(tmp_path), "--proximal-distance", str(DISTANCE)]) == 0
    out = capsys.readouterr().out.splitlines()
    assert out[0].startswith("chromosome 22: length 8000") and "proximal5IG 950 in 3" in out[0]
    assert "intergenic_RNA 1030 in 5, intergenicAR 200 in 2, " in out[0]
    assert tc.main(["--chrm", "22", "--data-root", str(tmp_path), "--proximal-distance", "100"]) == 0
    # windows of 100: 900-1000, 6400-6500 and 7450-7500 (7400-7450 is the LINE); 6000-6100 is the lncRNA AS
    assert "proximal5IG 250 in 3" in capsys.readouterr().out.splitlines()[0]
