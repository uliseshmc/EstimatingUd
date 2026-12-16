"""Tests of the intergenic RNA class (synthetic genes, answers worked by hand)."""

import io
import random

import pytest

from estimating_ud import genic_coords as gc
from estimating_ud import rna_coords as rc

GENIC = [(1000, 2000), (5000, 6000)]  # merged protein-coding gene spans of the made-up chromosome
HEADER = "species\tseqid\tstart\tstop\tstrand"


def rna(name, exons, strand=1, biotype="lncRNA", start=None, stop=None):
    """A gene with one transcript: its span runs from the first exon to the last, introns included."""
    exons = tuple(gc.merge(exons))
    span = (exons[0][0], exons[-1][1])
    lo = span[0] if start is None else start
    hi = span[1] if stop is None else stop
    return rc.AnnotatedGene(name, biotype, lo, hi, strand, exons, (span,), transcripts=1)


def positions(intervals):
    return {p for start, stop in intervals for p in range(start, stop)}


# ---- the class


def test_whole_transcripts_in_a_gap_across_a_gene_edge_and_inside_a_gene():
    genes = [
        rna("GAP", [(100, 200), (300, 400)]),  # its intron 200-300 is taken too
        rna("EDGE", [(900, 1100)]),  # 900-1000 is intergenic, 1000-1100 inside the first gene span
        rna("INSIDE", [(1500, 1600)]),
        rna("EDGE2", [(5900, 5950), (6050, 6100)], strand=-1),  # the edge falls in its intron
    ]
    part = rc.build_intergenic_rna(genes, GENIC)
    assert part.intergenic_rna == [(100, 400), (900, 1000), (6000, 6100)]
    assert part.in_genic == [(1000, 1100), (1500, 1600), (5900, 6000)]
    assert part.removed == []
    assert part.sizes() == {"rna_transcripts": 800, "intergenic_RNA": 500, "rows": 3, "of_which_exon": 350,
                            "in_protein_coding_spans": 300, "removed_other_biotypes": 0}
    assert part.rna_genes == {"lncRNA": 4} and part.kept_by_biotype == {"lncRNA": 500}


def test_transcripts_touching_a_span_boundary_give_no_empty_row():
    genes = [rna("BEFORE", [(950, 1000)]), rna("AFTER", [(2000, 2050)]), rna("FIRST", [(1000, 1010)]), rna("LAST", [(1990, 2000)])]
    part = rc.build_intergenic_rna(genes, GENIC)
    assert part.intergenic_rna == [(950, 1000), (2000, 2050)]  # half-open: position 1000 is genic, 2000 is not
    assert part.in_genic == [(1000, 1010), (1990, 2000)]


def test_exons_of_other_biotypes_are_removed_but_not_their_introns():
    pseudogene = rna("PSEUDO", [(300, 350), (450, 500)], biotype="transcribed_unprocessed_pseudogene")
    tec = rna("TEC1", [(700, 720)], biotype="TEC")
    in_rna_intron = rna("PSEUDO2", [(2300, 2350)], biotype="processed_pseudogene")
    ig = rna("IGV", [(8000, 8100)], biotype="IG_V_gene")  # overlaps no RNA gene: removes nothing
    genes = [
        rna("PARTLY", [(320, 380)]),  # 320-350 is pseudogene exon
        rna("IN_INTRON", [(400, 440)]),  # inside the pseudogene's intron: kept
        rna("ON_TEC", [(690, 730)]),
        rna("HOST", [(2100, 2200), (2600, 2700)]),  # a pseudogene exon lies in its intron and is cut out
        pseudogene, tec, in_rna_intron, ig,
    ]
    part = rc.build_intergenic_rna(genes, GENIC)
    assert part.intergenic_rna == [(350, 380), (400, 440), (690, 700), (720, 730), (2100, 2300), (2350, 2700)]
    assert part.removed == [(320, 350), (700, 720), (2300, 2350)]
    assert part.removed_by_biotype == {"transcribed_unprocessed_pseudogene": 30, "TEC": 20, "processed_pseudogene": 50}
    assert part.sizes()["removed_other_biotypes"] == 100
    assert part.sizes()["of_which_exon"] == 30 + 40 + 20 + 200  # the intron of HOST is not exon


def test_an_exon_of_another_biotype_inside_a_gene_span_is_not_counted_as_removed():
    genes = [rna("INSIDE", [(1500, 1600)]), rna("PSEUDO", [(1550, 1650)], biotype="processed_pseudogene")]
    part = rc.build_intergenic_rna(genes, GENIC)
    assert part.intergenic_rna == [] and part.removed == [] and part.in_genic == [(1500, 1600)]


def test_every_one_of_the_ten_biotypes_is_rna_and_protein_coding_is_ignored():
    genes = [rna(f"R{i}", [(100 * i, 100 * i + 10)], biotype=biotype) for i, biotype in enumerate(rc.RNA_BIOTYPES)]
    genes.append(rna("PC", [(3000, 3100)], biotype="protein_coding"))  # its span is not in GENIC here; still not RNA, not removed
    genes.append(rna("LINC", [(4000, 4100)], biotype="lincRNA"))  # not a Human gene biotype name: another biotype
    part = rc.build_intergenic_rna(genes, GENIC)
    assert part.intergenic_rna == [(100 * i, 100 * i + 10) for i in range(10)]
    assert part.rna_genes == dict.fromkeys(rc.RNA_BIOTYPES, 1)
    assert part.removed == []


def test_strand_column_follows_the_rna_genes_and_is_zero_where_both_strands_contribute():
    genes = [
        rna("PLUS", [(100, 150), (180, 200)], strand=1),
        rna("MINUS", [(300, 400)], strand=-1),
        rna("TOUCH_PLUS", [(500, 550)], strand=1),
        rna("TOUCH_MINUS", [(550, 600)], strand=-1),  # touches the gene before it: one merged row
        rna("OVER_PLUS", [(700, 760)], strand=1),
        rna("OVER_MINUS", [(740, 800)], strand=-1),
        rna("HOST", [(2100, 2150), (2400, 2450)], strand=1),
        rna("NESTED", [(2200, 2300)], strand=-1),  # inside the intron of HOST: one row, both strands
    ]
    part = rc.build_intergenic_rna(genes, GENIC)
    assert rc.ref_coords_rows(part, "22") == [
        ("homo_sapiens", "22", 100, 200, 1),
        ("homo_sapiens", "22", 300, 400, -1),
        ("homo_sapiens", "22", 500, 600, 0),
        ("homo_sapiens", "22", 700, 800, 0),
        ("homo_sapiens", "22", 2100, 2450, 0),
    ]


def random_gene(rng, name, biotype):
    start = rng.randint(0, 900)
    cuts = sorted(rng.sample(range(start, start + 120), 2 * rng.randint(1, 3)))
    exons = [(cuts[2 * i], cuts[2 * i + 1]) for i in range(len(cuts) // 2)]
    return rna(name, exons, strand=rng.choice((1, -1)), biotype=biotype)


def test_class_against_position_sets():
    """The table is exactly the RNA transcript positions outside the gene spans and outside every other exon."""
    rng = random.Random(11)
    biotypes = ("lncRNA", "snRNA", "miRNA", "processed_pseudogene", "TEC", "IG_V_gene")
    for trial in range(200):
        genes = [random_gene(rng, f"G{i}", rng.choice(biotypes)) for i in range(rng.randint(1, 8))]
        if not any(g.biotype in rc.RNA_BIOTYPES for g in genes):
            continue
        cuts = sorted(rng.sample(range(0, 1100), 2 * rng.randint(0, 3)))
        genic = [(cuts[2 * i], cuts[2 * i + 1]) for i in range(len(cuts) // 2)]
        part = rc.build_intergenic_rna(genes, genic)
        rna_pos = {p for g in genes if g.biotype in rc.RNA_BIOTYPES for p in range(g.start, g.stop)}
        exon_pos = {p for g in genes if g.biotype in rc.RNA_BIOTYPES for p in positions(g.exons)}
        other_pos = {p for g in genes if g.biotype not in rc.RNA_BIOTYPES for p in positions(g.exons)}
        genic_pos = positions(genic)
        assert positions(part.intergenic_rna) == rna_pos - genic_pos - other_pos, trial
        assert positions(part.in_genic) == rna_pos & genic_pos, trial
        assert positions(part.removed) == (rna_pos - genic_pos) & other_pos, trial
        assert part.sizes()["of_which_exon"] == len(exon_pos - genic_pos - other_pos), trial
        assert part.intergenic_rna == gc.merge(part.intergenic_rna), trial  # sorted, merged, no empty row
        for _, _, start, stop, strand in rc.ref_coords_rows(part, "22"):
            strands = {g.strand for g in genes if g.biotype in rc.RNA_BIOTYPES and set(range(g.start, g.stop)) & set(range(start, stop))}
            assert strand == (0 if len(strands) == 2 else strands.pop()), trial


# ---- refusals


def test_an_exon_outside_its_gene_span_is_refused():
    with pytest.raises(ValueError, match="outside their span.*SHORT"):
        rc.build_intergenic_rna([rna("SHORT", [(100, 200), (300, 400)], stop=350)], GENIC)
    with pytest.raises(ValueError, match="outside their span"):
        rc.build_intergenic_rna([rna("OK", [(100, 200)]), rna("PC", [(3000, 3100)], biotype="protein_coding", start=3050)], GENIC)
    # a pseudogene is not checked: nothing depends on its span
    rc.build_intergenic_rna([rna("OK", [(100, 200)]), rna("PSEUDO", [(300, 400)], biotype="pseudogene", stop=350)], GENIC)


def test_a_gene_span_that_its_transcripts_do_not_cover_is_refused_outside_the_genes_only():
    with pytest.raises(ValueError, match="150 positions .* in the span of an RNA gene and in none of its transcripts"):
        rc.build_intergenic_rna([rna("WIDE", [(100, 200)], start=50, stop=300)], GENIC)
    no_transcript = rc.AnnotatedGene("NOTRANSCRIPT", "miRNA", 100, 200, 1)
    with pytest.raises(ValueError, match="100 positions"):
        rc.build_intergenic_rna([rna("OK", [(300, 400)]), no_transcript], GENIC)
    # two transcripts with a stretch of the gene between them
    apart = rc.AnnotatedGene("APART", "lncRNA", 100, 400, 1, ((100, 200), (300, 400)), ((100, 200), (300, 400)), 2)
    with pytest.raises(ValueError, match="100 positions"):
        rc.build_intergenic_rna([apart], GENIC)
    # inside a protein-coding gene the difference changes nothing in the table: accepted
    part = rc.build_intergenic_rna([rna("OK", [(300, 400)]), rna("WIDE_IN", [(1500, 1600)], start=1400, stop=1700)], GENIC)
    assert part.intergenic_rna == [(300, 400)]


def test_check_partition_finds_a_table_that_is_not_what_it_claims():
    genes = [rna("A", [(100, 200), (900, 1100)]), rna("P", [(150, 160)], biotype="TEC")]
    good = rc.build_intergenic_rna(genes, GENIC)
    assert good.intergenic_rna == [(100, 150), (160, 1000)]
    for broken, message in (
        ([(100, 150), (160, 1050)], "shares positions"),  # reaches into a gene span
        ([(100, 1000)], "shares positions"),  # keeps the TEC exon
        ([(100, 150)], "are not the RNA transcripts"),  # drops RNA sequence
        ([(100, 150), (160, 600), (500, 1000)], "shares positions"),  # overlaps itself
        ([(100, 150), (160, 160), (160, 1000)], "empty or inverted"),
    ):
        part = rc.RnaPartition(**{**vars(good), "intergenic_rna": broken})
        with pytest.raises(RuntimeError, match=message):
            rc.check_partition(part)
    rc.check_partition(good)


# ---- files and the install


def install_connection(genes=None, transcripts=None):
    """A duckdb connection with the two tables eti install writes, holding a few made-up genes."""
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
    if genes is None:
        genes = [
            (1, "PC1", "protein_coding", 11, "22", 1000, 2000, 1),
            (2, "LNC1", "lncRNA", 21, "22", 100, 420, 1),  # two transcripts, the second not the canonical one
            (3, "LNC2", "lncRNA", 31, "22", 950, 1100, -1),  # across the edge of PC1
            (4, "PSEUDO", "processed_pseudogene", 41, "22", 380, 400, 1),
            (5, "MIR", "miRNA", 51, "22", 2500, 2580, -1),
            (6, "PC21", "protein_coding", 61, "21", 1000, 2000, 1),
            (7, "LNC21", "lncRNA", 71, "21", 1500, 1600, 1),  # wholly inside PC21: chromosome 21 has no intergenic RNA
            (8, "PCX", "protein_coding", 81, "X", 1000, 2000, 1),  # a transcript with an lncRNA biotype does not make it RNA
            (9, "LNCX", "lncRNA", 91, "X", 3000, 3100, 1),
        ]
    if transcripts is None:
        transcripts = [
            (1, 11, "22", 1, [(1000, 1200), (1800, 2000)], [(1100, 1200), (1800, 1900)], "protein_coding"),
            (2, 21, "22", 1, [(100, 200), (300, 400)], None, "lncRNA"),
            (2, 22, "22", 1, [(150, 250), (410, 420)], None, "retained_intron"),
            (3, 31, "22", -1, [(950, 1100)], None, "lncRNA"),
            (4, 41, "22", 1, [(380, 400)], None, "processed_pseudogene"),
            (5, 51, "22", -1, [(2500, 2580)], None, "miRNA"),
            (6, 61, "21", 1, [(1000, 2000)], [(1000, 2000)], "protein_coding"),
            (7, 71, "21", 1, [(1500, 1600)], None, "lncRNA"),
            (8, 81, "X", 1, [(1000, 2000)], [(1000, 2000)], "protein_coding"),
            (8, 82, "X", 1, [(1000, 1500)], None, "lncRNA"),
            (9, 91, "X", 1, [(3000, 3100)], None, "lncRNA"),
        ]
    conn.executemany(
        "INSERT INTO gene_attr VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
        [(gid, name, biotype, canonical, seqid, "chromosome", start, stop, strand, None, None)
         for gid, name, biotype, canonical, seqid, start, stop, strand in genes],
    )
    conn.executemany(
        "INSERT INTO transcript_attr VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
        [(gid, tid, seqid, "chromosome", min(s for s, _ in exons), max(e for _, e in exons), strand, blob(exons),
          blob(cds) if cds else None, f"T{tid}", biotype, None)
         for gid, tid, seqid, strand, exons, cds, biotype in transcripts],
    )
    return conn


def all_biotypes_connection():
    """The default install plus one gene of each RNA biotype it lacks, on another sequence."""
    conn = install_connection()
    have = {"lncRNA", "miRNA"}
    extra = [(100 + i, f"EXTRA{i}", biotype, None, "MT", "chromosome", 10, 20, 1, None, None)
             for i, biotype in enumerate(b for b in rc.RNA_BIOTYPES if b not in have)]
    conn.executemany("INSERT INTO gene_attr VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)", extra)
    return conn


def write_intergenic(root, seqid, intervals):
    path = root / "intergenic_coordinates" / f"chrom{seqid}_intergenic.tsv"
    gc.write_ref_coords(path, [("homo_sapiens", seqid, start, stop, 1) for start, stop in intervals])
    return path


def test_genes_with_all_exons_reads_every_transcript_of_every_biotype():
    genes = {g.stable_id: g for g in rc.genes_with_all_exons(install_connection(), "22")}
    assert set(genes) == {"PC1", "LNC1", "LNC2", "PSEUDO", "MIR"}
    lnc = genes["LNC1"]
    assert lnc.exons == ((100, 250), (300, 400), (410, 420)) and lnc.transcripts == 2  # both transcripts, merged
    assert lnc.transcript_spans == ((100, 420),)  # 100-400 and 150-420, introns included
    assert (lnc.start, lnc.stop, lnc.strand, lnc.biotype) == (100, 420, 1, "lncRNA")
    assert genes["LNC2"].strand == -1 and genes["PC1"].exons == ((1000, 1200), (1800, 2000))
    assert genes["PC1"].transcript_spans == ((1000, 2000),)


def test_a_gene_without_a_transcript_is_read_with_no_exons():
    conn = install_connection(genes=[(1, "PC", "protein_coding", 11, "22", 1000, 2000, 1), (2, "MIR", "miRNA", 21, "22", 100, 200, 1)],
                              transcripts=[(1, 11, "22", 1, [(1000, 2000)], None, "protein_coding")])
    genes = {g.stable_id: g for g in rc.genes_with_all_exons(conn, "22")}
    assert genes["MIR"].exons == () and genes["MIR"].transcript_spans == () and genes["MIR"].transcripts == 0


def test_write_chromosome_writes_the_table(tmp_path):
    intergenic = write_intergenic(tmp_path, "22", [(0, 1000), (2000, 9000)])
    part = rc.write_chromosome(install_connection(), "22", tmp_path / "rna_coordinates", intergenic)
    # LNC1 from 100 to 420 without the pseudogene exon 380-400; LNC2 up to the edge of PC1; the miRNA
    assert (tmp_path / "rna_coordinates" / "chrom22_intergenic_RNA.tsv").read_text().splitlines() == [
        HEADER,
        "homo_sapiens\t22\t100\t380\t1",
        "homo_sapiens\t22\t400\t420\t1",
        "homo_sapiens\t22\t950\t1000\t-1",
        "homo_sapiens\t22\t2500\t2580\t-1",
    ]
    assert part.sizes() == {"rna_transcripts": 550, "intergenic_RNA": 430, "rows": 4, "of_which_exon": 370,
                            "in_protein_coding_spans": 100, "removed_other_biotypes": 20}
    assert part.removed_by_biotype == {"processed_pseudogene": 20}
    assert part.rna_genes == {"lncRNA": 2, "miRNA": 1} and part.kept_by_biotype == {"lncRNA": 350, "miRNA": 80}


def test_the_gene_biotype_decides_not_the_transcript_biotype(tmp_path):
    intergenic = write_intergenic(tmp_path, "X", [(0, 1000), (2000, 9000)])
    rc.write_chromosome(install_connection(), "X", tmp_path, intergenic)
    assert (tmp_path / "chromX_intergenic_RNA.tsv").read_text().splitlines() == [HEADER, "homo_sapiens\tX\t3000\t3100\t1"]


def test_write_chromosome_refusals_write_nothing(tmp_path):
    out = tmp_path / "out"
    conn = install_connection()
    with pytest.raises(ValueError, match="no protein-coding genes"):
        rc.write_chromosome(conn, "MT", out, write_intergenic(tmp_path, "MT", [(0, 100)]))
    with pytest.raises(FileNotFoundError, match="ud intergenic-coords"):
        rc.write_chromosome(conn, "22", out, tmp_path / "intergenic_coordinates" / "missing.tsv")
    with pytest.raises(ValueError, match="empty table"):  # the only RNA gene of chromosome 21 is inside a gene
        rc.write_chromosome(conn, "21", out, write_intergenic(tmp_path, "21", [(0, 1000), (2000, 9000)]))
    with pytest.raises(RuntimeError, match="50 positions of the RNA table are not in"):  # a table of other rules: 950-1000 is genic there
        rc.write_chromosome(conn, "22", out, write_intergenic(tmp_path, "22", [(0, 950), (2000, 9000)]))
    with pytest.raises(ValueError, match="holds a row of chromosome"):
        path = write_intergenic(tmp_path, "22", [(0, 1000), (2000, 9000)])
        path.write_text(path.read_text().replace("\t22\t", "\t21\t"))
        rc.write_chromosome(conn, "22", out, path)
    outside = install_connection(
        genes=[(1, "PC", "protein_coding", 11, "22", 1000, 2000, 1), (2, "LNC", "lncRNA", 21, "22", 100, 150, 1)],
        transcripts=[(1, 11, "22", 1, [(1000, 2000)], None, "protein_coding"), (2, 21, "22", 1, [(100, 200)], None, "lncRNA")],
    )
    with pytest.raises(ValueError, match="chromosome 22: refusing to write the table: 1 genes have an exon outside"):
        rc.write_chromosome(outside, "22", out, write_intergenic(tmp_path, "22", [(0, 1000), (2000, 9000)]))
    uncovered = install_connection(
        genes=[(1, "PC", "protein_coding", 11, "22", 1000, 2000, 1), (2, "LNC", "lncRNA", 21, "22", 100, 300, 1)],
        transcripts=[(1, 11, "22", 1, [(1000, 2000)], None, "protein_coding"), (2, 21, "22", 1, [(100, 200)], None, "lncRNA")],
    )
    with pytest.raises(ValueError, match="chromosome 22: refusing to write the table: 100 positions"):
        rc.write_chromosome(uncovered, "22", out, write_intergenic(tmp_path, "22", [(0, 1000), (2000, 9000)]))
    assert not out.exists()


def test_check_biotypes_refuses_a_name_that_selects_no_gene():
    with pytest.raises(ValueError, match="rRNA, snRNA, scaRNA, snoRNA, ribozyme, vault_RNA, misc_RNA, sRNA"):
        rc.check_biotypes(install_connection())  # the default install has lncRNA and miRNA genes only
    counts = rc.check_biotypes(all_biotypes_connection())
    assert counts["lncRNA"] == 4 and counts["miRNA"] == 1 and set(counts) == set(rc.RNA_BIOTYPES)


def test_run_writes_every_requested_chromosome_and_reports(tmp_path, monkeypatch):
    monkeypatch.setattr(rc, "open_annotation", lambda install, species="human": (all_biotypes_connection(), "homo_sapiens", None))
    for seqid in ("22", "X"):
        write_intergenic(tmp_path, seqid, [(0, 1000), (2000, 9000)])
    lines = []
    written = rc.run(tmp_path, ["22", "X"], report=lines.append)
    assert written == [tmp_path / "rna_coordinates" / f"chrom{c}_intergenic_RNA.tsv" for c in ("22", "X")]
    assert all(path.is_file() for path in written)
    assert lines == [
        "chromosome 22: rna_transcripts 550, intergenic_RNA 430, rows 4, of_which_exon 370, in_protein_coding_spans 100, "
        "removed_other_biotypes 20; removed on exons of: processed_pseudogene 20",
        "chromosome X: rna_transcripts 100, intergenic_RNA 100, rows 1, of_which_exon 100, in_protein_coding_spans 0, "
        "removed_other_biotypes 0; removed on exons of: none",
        "total: rna_transcripts 650, intergenic_RNA 530, rows 5, of_which_exon 470, in_protein_coding_spans 100, removed_other_biotypes 20",
        "RNA genes: lncRNA 3, miRNA 1",
        "intergenic_RNA bases in transcripts of: lncRNA 450, miRNA 80",
        "removed on exons of: processed_pseudogene 20",
    ]
    elsewhere = rc.run(tmp_path, ["X"], outdir=tmp_path / "elsewhere")
    assert elsewhere == [tmp_path / "elsewhere" / "chromX_intergenic_RNA.tsv"]


def test_run_stops_before_writing_when_a_biotype_is_missing(tmp_path, monkeypatch):
    monkeypatch.setattr(rc, "open_annotation", lambda install, species="human": (install_connection(), "homo_sapiens", None))
    write_intergenic(tmp_path, "22", [(0, 1000), (2000, 9000)])
    with pytest.raises(ValueError, match="no gene of the annotation has the biotype"):
        rc.run(tmp_path, ["22"])
    assert not (tmp_path / "rna_coordinates").exists()
