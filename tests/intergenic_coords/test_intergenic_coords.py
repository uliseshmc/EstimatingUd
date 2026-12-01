"""Tests of the intergenic coordinate tables (synthetic genes, answers worked by hand)."""

import random

import pytest
from click.testing import CliRunner

from estimating_ud import genic_coords as gc
from estimating_ud import intergenic_coords as ic

SPECIES = "homo_sapiens"


def gene(name, start, stop, strand, seqid="22"):
    return gc.Gene(stable_id=name, seqid=seqid, start=start, stop=stop, strand=strand)


def positions(rows):
    return {p for row in rows for p in range(row[0], row[1])}


# One made-up chromosome of 30,000 bases, worked by hand for a proximal distance of 3,000.
#   A + 5000-6000 and B - 5500-7000 overlap  -> one block 5000-7000 (A starts it, B ends it); N is nested in it
#   C + 9000-10000, D + 20000-21000, E - 24000-25000
#   gap     0- 5000  chromosome start, before A(+): upstream of A      -> distal 0-2000, proximal 5' 2000-5000
#   gap  7000- 9000  after B(-), before C(+): upstream of both         -> all proximal 5' (2 kb, divergent)
#   gap 10000-20000  after C(+), before D(+): 10 kb                    -> 3' 10000-13000, distal, 5' 17000-20000
#   gap 21000-24000  after D(+), before E(-): downstream of both       -> all proximal 3' (3 kb, convergent)
#   gap 25000-30000  after E(-), chromosome end: upstream of E         -> proximal 5' 25000-28000, distal 28000-30000
LENGTH = 30000
GENES = [
    gene("A", 5000, 6000, 1),
    gene("B", 5500, 7000, -1),
    gene("N", 5200, 5300, 1),
    gene("C", 9000, 10000, 1),
    gene("D", 20000, 21000, 1),
    gene("E", 24000, 25000, -1),
]
GENIC = [(5000, 7000), (9000, 10000), (20000, 21000), (24000, 25000)]
INTERGENIC = [(0, 5000), (7000, 9000), (10000, 20000), (21000, 24000), (25000, 30000)]
PROXIMAL5 = [(2000, 5000, 1), (7000, 9000, 0), (17000, 20000, 1), (25000, 28000, -1)]
PROXIMAL3 = [(10000, 13000, 1), (21000, 24000, 0)]
DISTAL = [(0, 2000, 1), (13000, 17000, 1), (28000, 30000, 1)]
# the protein-coding genes themselves, one row each: sorted by start, stop and gene ID, with their own strand
INTRAGENIC = [(5000, 6000, 1), (5200, 5300, 1), (5500, 7000, -1), (9000, 10000, 1), (20000, 21000, 1), (24000, 25000, -1)]


# ---- one gap


@pytest.mark.parametrize(
    ("strand", "side", "expected"),
    [(1, "low", "proximal3"), (1, "high", "proximal5"), (-1, "low", "proximal5"), (-1, "high", "proximal3")],
)
def test_side_class(strand, side, expected):
    assert ic.side_class(strand, side) == expected


def test_side_class_rejects_bad_input():
    with pytest.raises(ValueError, match="strand"):
        ic.side_class(0, "low")
    with pytest.raises(ValueError, match="side"):
        ic.side_class(1, "left")


def split(length, low, high, distance=3000, start=10000):
    return ic.split_gap(start, start + length, low, high, distance)


@pytest.mark.parametrize(
    ("low", "high", "expected"),
    [
        (1, 1, {"proximal3": [(10000, 13000, 1)], "distal": [(13000, 15000, 1)], "proximal5": [(15000, 18000, 1)]}),
        (-1, -1, {"proximal5": [(10000, 13000, -1)], "distal": [(13000, 15000, 1)], "proximal3": [(15000, 18000, -1)]}),
        (-1, 1, {"proximal5": [(10000, 13000, -1), (15000, 18000, 1)], "distal": [(13000, 15000, 1)], "proximal3": []}),
        (1, -1, {"proximal3": [(10000, 13000, 1), (15000, 18000, -1)], "distal": [(13000, 15000, 1)], "proximal5": []}),
    ],
)
def test_long_gap_has_a_window_on_each_side(low, high, expected):
    assert split(8000, low, high) == expected


def test_gap_of_exactly_twice_the_distance_has_no_distal():
    assert split(6000, 1, 1) == {"proximal3": [(10000, 13000, 1)], "distal": [], "proximal5": [(13000, 16000, 1)]}


def test_tandem_gap_gives_the_upstream_window_its_full_distance():
    # CECR2 (+) ends at 17,558,151 and SLC25A18 (+) starts at 17,563,449 on chromosome 22: 5,298 bases
    got = ic.split_gap(17558151, 17563449, 1, 1)
    assert got == {"proximal5": [(17560449, 17563449, 1)], "proximal3": [(17558151, 17560449, 1)], "distal": []}
    # two minus-strand genes: the upstream side of the second gene... is the low end of the gap
    assert split(5298, -1, -1) == {"proximal5": [(10000, 13000, -1)], "proximal3": [(13000, 15298, -1)], "distal": []}


@pytest.mark.parametrize("length", [1, 2000, 3000])
@pytest.mark.parametrize("strand", [1, -1])
def test_tandem_gap_no_longer_than_the_distance_is_all_upstream(length, strand):
    assert split(length, strand, strand) == {"proximal5": [(10000, 10000 + length, strand)], "proximal3": [], "distal": []}


def test_short_gap_between_divergent_or_convergent_genes_takes_one_label():
    assert split(4000, -1, 1) == {"proximal5": [(10000, 14000, 0)], "proximal3": [], "distal": []}
    assert split(4000, 1, -1) == {"proximal3": [(10000, 14000, 0)], "proximal5": [], "distal": []}
    assert split(1, -1, 1) == {"proximal5": [(10000, 10001, 0)], "proximal3": [], "distal": []}


def test_gap_at_a_chromosome_end_has_one_window():
    assert split(5000, None, 1) == {"distal": [(10000, 12000, 1)], "proximal5": [(12000, 15000, 1)], "proximal3": []}
    assert split(5000, None, -1) == {"distal": [(10000, 12000, 1)], "proximal3": [(12000, 15000, -1)], "proximal5": []}
    assert split(5000, 1, None) == {"proximal3": [(10000, 13000, 1)], "distal": [(13000, 15000, 1)], "proximal5": []}
    assert split(1000, -1, None) == {"proximal5": [(10000, 11000, -1)], "proximal3": [], "distal": []}
    assert split(1000, None, None) == {"distal": [(10000, 11000, 1)], "proximal5": [], "proximal3": []}


def test_empty_gap_and_distance_limits():
    assert split(0, 1, 1) == {"proximal5": [], "proximal3": [], "distal": []}
    assert ic.split_gap(500, 400, 1, 1) == {"proximal5": [], "proximal3": [], "distal": []}
    assert split(100, 1, -1, distance=0) == {"distal": [(10000, 10100, 1)], "proximal5": [], "proximal3": []}
    assert split(100, 1, 1, distance=10) == {"proximal3": [(10000, 10010, 1)], "distal": [(10010, 10090, 1)], "proximal5": [(10090, 10100, 1)]}
    with pytest.raises(ValueError, match="negative"):
        split(100, 1, 1, distance=-1)


def reference_gap(start, stop, low, high, distance):
    """Position by position: 5' if within the distance of a gene whose upstream side faces the gap,
    otherwise 3' if within the distance of a gene whose downstream side faces it, otherwise distal."""
    out = {name: set() for name in ic.CLASSES}
    for p in range(start, stop):
        near_low = low is not None and p - start < distance
        near_high = high is not None and stop - 1 - p < distance
        upstream = (near_low and low == -1) or (near_high and high == 1)
        downstream = (near_low and low == 1) or (near_high and high == -1)
        out["proximal5" if upstream else "proximal3" if downstream else "distal"].add(p)
    return out


def test_split_gap_matches_the_position_by_position_rule():
    rng = random.Random(11)
    for _ in range(3000):
        start = rng.randrange(0, 50)
        length = rng.randrange(0, 60)
        low, high = rng.choice([1, -1, None]), rng.choice([1, -1, None])
        distance = rng.randrange(0, 25)
        got = ic.split_gap(start, start + length, low, high, distance)
        assert {name: positions(rows) for name, rows in got.items()} == reference_gap(start, start + length, low, high, distance)
        assert sum(stop - begin for rows in got.values() for begin, stop, _ in rows) == length  # no position twice


# ---- one chromosome


def test_chromosome_worked_by_hand():
    part = ic.build_intergenic(GENES, LENGTH)
    assert part.genic == GENIC
    assert part.intergenic == INTERGENIC
    assert part.proximal5 == PROXIMAL5
    assert part.proximal3 == PROXIMAL3
    assert part.distal == DISTAL
    assert part.sizes() == {"genic": 5000, "intergenic": 25000, "proximal5": 11000, "proximal3": 6000, "distal": 8000}
    ic.check_partition(part)


def test_gene_order_and_nested_genes_do_not_matter():
    expected = ic.build_intergenic(GENES, LENGTH)
    assert ic.build_intergenic(list(reversed(GENES)), LENGTH) == expected
    assert ic.build_intergenic([g for g in GENES if g.stable_id != "N"], LENGTH) == expected
    # a minus-strand gene nested at neither edge does not change the labels of the block's neighbours
    assert ic.build_intergenic([*GENES, gene("N2", 5100, 5900, -1)], LENGTH) == expected


def test_genic_is_the_merged_span_table_of_genic_coords():
    assert ic.build_intergenic(GENES, LENGTH).genic == gc.build_partition(GENES).genes_merged
    assert [(b.start, b.stop) for b in ic.gene_blocks(GENES)] == GENIC
    first = ic.gene_blocks(GENES)[0]
    assert (first.low_strands, first.high_strands) == (frozenset({1}), frozenset({-1}))
    assert ic.gene_blocks([]) == []


def test_genes_reaching_the_chromosome_ends_leave_no_end_gap():
    part = ic.build_intergenic([gene("a", 0, 100, 1), gene("b", 100, 250, -1), gene("c", 900, 1000, 1)], 1000, distance=50)
    assert part.genic == [(0, 250), (900, 1000)]  # touching genes merge
    assert part.intergenic == [(250, 900)]
    assert part.proximal5 == [(250, 300, -1), (850, 900, 1)]  # upstream of b (-) and upstream of c (+)
    assert part.proximal3 == []
    assert part.distal == [(300, 850, 1)]
    ic.check_partition(part)


def test_build_intergenic_refuses_what_it_cannot_label():
    with pytest.raises(ValueError, match="no genes"):
        ic.build_intergenic([], 1000)
    with pytest.raises(ValueError, match="outside a chromosome"):
        ic.build_intergenic([gene("a", 100, 1200, 1)], 1000)
    both = [gene("a", 100, 200, 1), gene("b", 150, 200, -1), gene("c", 900, 950, 1)]
    with pytest.raises(ValueError, match="both strands"):
        ic.build_intergenic(both, 2000)
    # the same pair is harmless where no gap touches the shared edge
    ic.build_intergenic([gene("a", 100, 200, 1), gene("b", 150, 200, -1), gene("c", 180, 950, 1)], 2000)


def reference_chromosome(genes, length, distance):
    """Class of every position, found without intervals. Returns None where the rules give no label
    (genes of both strands end at the edge of a gap)."""
    genic = {p for g in genes for p in range(g.start, g.stop)}
    out = {name: set() for name in ic.CLASSES}
    for p in range(length):
        if p in genic:
            continue
        left = p - 1
        while left >= 0 and left not in genic:
            left -= 1
        right = p + 1
        while right < length and right not in genic:
            right += 1
        upstream = downstream = False
        if left >= 0:
            strands = {g.strand for g in genes if g.stop == left + 1}
            if len(strands) != 1:
                return None
            if p - left <= distance:
                upstream, downstream = upstream or strands == {-1}, downstream or strands == {1}
        if right < length:
            strands = {g.strand for g in genes if g.start == right}
            if len(strands) != 1:
                return None
            if right - p <= distance:
                upstream, downstream = upstream or strands == {1}, downstream or strands == {-1}
        out["proximal5" if upstream else "proximal3" if downstream else "distal"].add(p)
    return out


def test_chromosome_matches_the_position_by_position_rule():
    rng = random.Random(7)
    labelled = refused = 0
    for _ in range(400):
        length = rng.randrange(60, 400)
        genes = []
        for i in range(rng.randrange(1, 10)):
            start = rng.randrange(0, length - 1)
            genes.append(gene(f"g{i}", start, rng.randrange(start + 1, min(length, start + 60) + 1), rng.choice([1, -1])))
        distance = rng.randrange(1, 40)
        expected = reference_chromosome(genes, length, distance)
        if expected is None:
            refused += 1
            with pytest.raises(ValueError, match="both strands"):
                ic.build_intergenic(genes, length, distance)
            continue
        labelled += 1
        part = ic.build_intergenic(genes, length, distance)
        ic.check_partition(part)
        assert {name: positions(rows) for name, rows in part.classes().items()} == expected
        assert positions(part.genic) == {p for g in genes for p in range(g.start, g.stop)}
        assert positions(part.intergenic) == set(range(length)) - positions(part.genic)
    assert labelled > 200 and refused > 5  # both branches were exercised


@pytest.mark.parametrize(
    ("change", "message"),
    [
        (lambda part: part.distal.pop(), "do not equal the intergenic"),
        (lambda part: part.proximal3.append((2500, 2600, 1)), "classes overlap"),
        (lambda part: part.distal.append((700, 600, 1)), "empty or inverted"),
        (lambda part: part.genic.append((100, 200)), "genic and intergenic overlap"),
        (lambda part: part.genic.pop(), "do not equal the chromosome"),
    ],
)
def test_check_partition_notices_a_broken_partition(change, message):
    part = ic.build_intergenic(GENES, LENGTH)
    change(part)
    with pytest.raises(RuntimeError, match=message):
        ic.check_partition(part)


def test_gene_rows():
    assert ic.gene_rows(GENES, "22") == [(SPECIES, "22", *row) for row in INTRAGENIC]
    assert ic.gene_rows(reversed(GENES), "22", species="pan") == [("pan", "22", *row) for row in INTRAGENIC]
    # genes with the same coordinates are ordered by gene ID; a gene given end first is written start first
    tied = [gene("b", 10, 20, -1), gene("a", 10, 20, 1), gene("c", 9, 5, 1)]
    assert ic.gene_rows(tied, "1") == [(SPECIES, "1", 5, 9, 1), (SPECIES, "1", 10, 20, 1), (SPECIES, "1", 10, 20, -1)]
    assert ic.gene_rows([], "1") == []


def test_ref_coords_rows():
    part = ic.build_intergenic(GENES, LENGTH)
    assert ic.ref_coords_rows(part, "intergenic", "22") == [(SPECIES, "22", a, b, 1) for a, b in INTERGENIC]
    assert ic.ref_coords_rows(part, "proximal5", "22") == [(SPECIES, "22", *row) for row in PROXIMAL5]
    assert ic.ref_coords_rows(part, "distal", "22", species="pan") == [("pan", "22", *row) for row in DISTAL]


# ---- reading the install: non-coding genes are intergenic

NONCODING = [
    ("snRNA", 100, 200, 1),  # before the first protein-coding gene
    ("lncRNA", 6800, 7500, 1),  # overlaps the end of B: 6800-7000 is inside a protein-coding span
    ("lncRNA", 10000, 10500, -1),  # touches the end of C
    ("processed_pseudogene", 14000, 15000, -1),  # in the middle of a long gap
    ("lncRNA", 19990, 20000, -1),  # touches the start of D, on the other strand
    ("lncRNA", 26000, 29000, 1),  # beyond the last protein-coding gene
]


def install_connection(noncoding=NONCODING):
    """A duckdb connection with the two tables eti install writes: the genes above on chromosome 22."""
    duckdb = pytest.importorskip("duckdb")
    conn = duckdb.connect(":memory:")
    conn.sql("CREATE TABLE gene_attr (gene_id INTEGER, stable_id TEXT, biotype TEXT, canonical_transcript_id INTEGER, "
             "seqid TEXT, coord_system_name TEXT, start INTEGER, stop INTEGER, strand TINYINT, symbol TEXT, description TEXT)")
    conn.sql("CREATE TABLE transcript_attr (gene_id INTEGER, transcript_id INTEGER, seqid TEXT, coord_system_name TEXT, "
             "start INTEGER, stop INTEGER, strand TINYINT, transcript_spans BLOB, cds_spans BLOB, "
             "transcript_stable_id TEXT, transcript_biotype TEXT, cds_stable_id TEXT)")
    rows = [(g.stable_id, "protein_coding", "22", g.start, g.stop, g.strand) for g in GENES]
    rows += [(f"NC{i}", biotype, "22", start, stop, strand) for i, (biotype, start, stop, strand) in enumerate(noncoding)]
    rows += [("OTHER", "protein_coding", "21", 100, 200, 1), ("NCY", "lncRNA", "Y", 100, 200, 1)]
    conn.executemany(
        "INSERT INTO gene_attr VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
        [(i, name, biotype, None, seqid, "chromosome", start, stop, strand, None, None)
         for i, (name, biotype, seqid, start, stop, strand) in enumerate(rows, 1)],
    )
    return conn


def read_table(path):
    lines = path.read_text().splitlines()
    assert lines[0] == "species\tseqid\tstart\tstop\tstrand"
    return [tuple(int(v) for v in line.split("\t")[2:]) for line in lines[1:]]


def test_reader_returns_protein_coding_genes_only():
    genes = gc.genes_from_connection(install_connection(), "22")
    assert sorted(g.stable_id for g in genes) == ["A", "B", "C", "D", "E", "N"]


def test_noncoding_genes_are_intergenic(tmp_path):
    with_noncoding, without = tmp_path / "with", tmp_path / "without"
    sizes = ic.write_chromosome(install_connection(), "22", with_noncoding, LENGTH)
    ic.write_chromosome(install_connection(noncoding=[]), "22", without, LENGTH)
    assert sizes == {"genic": 5000, "intergenic": 25000, "proximal5": 11000, "proximal3": 6000, "distal": 8000}
    tables = {name: read_table(ic.coord_table_path(with_noncoding, "22", name)) for name in ic.COORD_TABLES}
    # the tables are those of the protein-coding genes alone: no gap is split, no window moves
    for name in ic.COORD_TABLES:
        assert ic.coord_table_path(with_noncoding, "22", name).read_bytes() == ic.coord_table_path(without, "22", name).read_bytes()
    assert tables["intragenic"] == INTRAGENIC  # protein-coding genes only: no non-coding gene is listed
    assert tables["intergenic"] == [(a, b, 1) for a, b in INTERGENIC]
    assert tables["proximal5"] == PROXIMAL5
    assert tables["proximal3"] == PROXIMAL3
    assert tables["distal"] == DISTAL
    # every non-coding position outside the protein-coding spans is intergenic, in exactly one class
    intergenic = positions(tables["intergenic"])
    genic = positions(GENIC)
    for _, start, stop, _ in NONCODING:
        outside = set(range(start, stop)) - genic
        assert outside <= intergenic
        assert sum(len(outside & positions(tables[name])) for name in ic.CLASSES) == len(outside)
    # the part of a non-coding gene inside a protein-coding span stays genic
    assert set(range(6800, 7000)) <= genic and not set(range(6800, 7000)) & intergenic
    # non-coding genes next to a protein-coding gene do not take or move its window
    assert positions(tables["proximal3"]) >= set(range(10000, 10500))  # downstream of C, although a lncRNA lies there
    assert positions(tables["proximal5"]) >= set(range(19990, 20000))  # upstream of D, whatever the lncRNA's strand


def test_write_chromosome_refuses_a_chromosome_without_protein_coding_genes(tmp_path):
    with pytest.raises(ValueError, match="no protein-coding genes"):
        ic.write_chromosome(install_connection(), "Y", tmp_path, 1000)
    assert not list(tmp_path.iterdir())


def fake_install(monkeypatch, lengths=None):
    lengths = lengths or {"22": LENGTH, "21": 1000}
    monkeypatch.setattr(ic, "open_annotation", lambda install: (install_connection(), SPECIES, None))
    monkeypatch.setattr(ic, "open_chromosome_lengths", lambda config, genome_name: lambda seqid: lengths[str(seqid)])


def test_run_writes_the_corrected_tables(tmp_path, monkeypatch):
    fake_install(monkeypatch)
    lines = []
    written = ic.run(tmp_path, ["22", "21"], report=lines.append)
    outdir = tmp_path / "intergenic_coordinates"  # the default: the folder the download wrappers read
    names = ["-intragenic.tsv", "_intergenic.tsv", "_proximal5_IG_coordinates.tsv", "_proximal3_IG_coordinates.tsv", "_distal_IG_coordinates.tsv"]
    assert written == [outdir / f"chrom{c}{n}" for c in ("22", "21") for n in names]
    assert sorted(p.name for p in outdir.iterdir()) == sorted(p.name for p in written)
    assert (outdir / "chrom22-intragenic.tsv").read_bytes() == (
        b"species\tseqid\tstart\tstop\tstrand\n"
        b"homo_sapiens\t22\t5000\t6000\t1\n"
        b"homo_sapiens\t22\t5200\t5300\t1\n"
        b"homo_sapiens\t22\t5500\t7000\t-1\n"
        b"homo_sapiens\t22\t9000\t10000\t1\n"
        b"homo_sapiens\t22\t20000\t21000\t1\n"
        b"homo_sapiens\t22\t24000\t25000\t-1\n"
    )
    assert read_table(outdir / "chrom21-intragenic.tsv") == [(100, 200, 1)]
    assert (outdir / "chrom22_proximal3_IG_coordinates.tsv").read_bytes() == (
        b"species\tseqid\tstart\tstop\tstrand\n"
        b"homo_sapiens\t22\t10000\t13000\t1\n"
        b"homo_sapiens\t22\t21000\t24000\t0\n"
    )
    assert read_table(outdir / "chrom21_proximal5_IG_coordinates.tsv") == [(0, 100, 1)]  # 100 bases before the gene
    assert read_table(outdir / "chrom21_proximal3_IG_coordinates.tsv") == [(200, 1000, 1)]
    assert lines[0] == "chromosome 22: genic 5000, intergenic 25000, proximal5 11000, proximal3 6000, distal 8000"
    assert lines[-1] == "total: genic 5100, intergenic 25900, proximal5 11100, proximal3 6800, distal 8000"


def test_run_takes_the_distance_and_the_output_folder(tmp_path, monkeypatch):
    fake_install(monkeypatch)
    written = ic.run(tmp_path, ["22"], outdir=tmp_path / "elsewhere", proximal_distance=1000)
    assert {p.parent for p in written} == {tmp_path / "elsewhere"}
    assert read_table(tmp_path / "elsewhere" / "chrom22_proximal5_IG_coordinates.tsv") == [
        (4000, 5000, 1), (7000, 8000, -1), (8000, 9000, 1), (19000, 20000, 1), (25000, 26000, -1)]
    assert not (tmp_path / "intergenic_coordinates").exists()


def test_run_replaces_the_tables_already_in_the_folder(tmp_path, monkeypatch):
    fake_install(monkeypatch)
    folder = tmp_path / "intergenic_coordinates"
    folder.mkdir()
    for name in ("chrom22-intragenic.tsv", "chrom22_distal_IG_coordinates.tsv"):
        (folder / name).write_text("an earlier table\n")
    (folder / "chrom21_intergenic.tsv").write_text("a table of a chromosome that is not written\n")
    (folder / "notes.txt").write_text("not a table\n")
    ic.run(tmp_path, ["22"])
    assert read_table(folder / "chrom22-intragenic.tsv") == INTRAGENIC
    assert read_table(folder / "chrom22_distal_IG_coordinates.tsv") == DISTAL
    assert (folder / "chrom21_intergenic.tsv").read_text() == "a table of a chromosome that is not written\n"
    assert (folder / "notes.txt").read_text() == "not a table\n"
    assert len(list(folder.iterdir())) == 5 + 2


def test_chromosome_lengths_come_from_the_sequence_store_opened_read_only(tmp_path, monkeypatch):
    h5seqs = pytest.importorskip("cogent3_h5seqs")
    eti_genome = pytest.importorskip("ensembl_tui._genome")
    calls = []

    class Store:
        def get_seq_length(self, seqid):
            return {"22": 50818468}[seqid]

    class Config:
        def installed_genome(self, species):
            return tmp_path / species

    def load(path, mode="unset", **kwargs):
        calls.append((path, mode))
        return Store()

    monkeypatch.setattr(h5seqs, "load_seqs_data_unaligned", load)
    length_of = ic.open_chromosome_lengths(Config(), SPECIES)
    assert length_of(22) == 50818468 and isinstance(length_of("22"), int)
    assert calls == [(tmp_path / SPECIES / eti_genome.SEQ_STORE_NAME, "r")]


# ---- command line


def test_cli_help_and_defaults():
    from estimating_ud.cli import main

    result = CliRunner().invoke(main, ["intergenic-coords", "--help"])
    assert result.exit_code == 0, result.output
    for option in ("--chrm", "--outdir", "--data-root", "--proximal-distance"):
        assert option in result.output
    assert "--legacy" not in result.output  # the mode that reproduced the notebook's tables was removed
    defaults = {param.name: param.default for param in main.commands["intergenic-coords"].params}
    assert defaults["proximal_distance"] == ic.PROXIMAL_DISTANCE == 3000


def test_cli_writes_the_corrected_tables(tmp_path, monkeypatch):
    from estimating_ud.cli import main

    fake_install(monkeypatch)
    result = CliRunner().invoke(main, ["intergenic-coords", "--chrm", "22", "--data-root", str(tmp_path)])
    assert result.exit_code == 0, result.output
    outdir = tmp_path / "intergenic_coordinates"
    assert ic.COORD_TABLES == ("intragenic", "intergenic", "proximal5", "proximal3", "distal")
    assert result.output.splitlines() == [str(ic.coord_table_path(outdir, "22", name)) for name in ic.COORD_TABLES]
    assert read_table(outdir / "chrom22-intragenic.tsv") == INTRAGENIC
    assert read_table(outdir / "chrom22_distal_IG_coordinates.tsv") == DISTAL
    result = CliRunner().invoke(main, ["intergenic-coords", "--chrm", "22", "--data-root", str(tmp_path),
                                       "--proximal-distance", "1000", "--outdir", str(tmp_path / "d1000")])
    assert result.exit_code == 0, result.output
    assert read_table(tmp_path / "d1000" / "chrom22_proximal3_IG_coordinates.tsv") == [(10000, 11000, 1), (21000, 22000, 1), (23000, 24000, -1)]


def test_cli_rejects_bad_options(tmp_path):
    from estimating_ud.cli import main

    runner = CliRunner()
    assert runner.invoke(main, ["intergenic-coords", "--chrm", "23", "--data-root", str(tmp_path)]).exit_code == 2
    assert runner.invoke(main, ["intergenic-coords", "--proximal-distance", "-5", "--data-root", str(tmp_path)]).exit_code == 2
    result = runner.invoke(main, ["intergenic-coords", "--legacy", "--outdir", str(tmp_path / "out"), "--data-root", str(tmp_path)])
    assert result.exit_code == 2 and "No such option" in result.output
    assert not (tmp_path / "out").exists()
