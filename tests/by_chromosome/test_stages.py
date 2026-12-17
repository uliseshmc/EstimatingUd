"""End-to-end run of the stages on the synthetic data root (chromosome 22 only)."""

import csv
import pickle

import pandas as pd
import pytest
from cogent3 import load_aligned_seqs

from estimating_ud import blocks_sitesin_trinucmodel as bk
from estimating_ud import regions
from estimating_ud.by_chromosome import align_cds, constraint, filter_noncds, fit, quality


def alnstat(path):
    return constraint.parse_alignment_length(path.read_text())


# The fits of the synthetic data root, as the code of 2026-12-17 gives them. The optimiser does not
# land on the same digits twice (two runs of that day differed by 0.009 in a log-likelihood, 3e-5 of
# an ENS and 3e-5 in a constraint), so the values are held within a tolerance many times that: a
# change of model, of parameter rules or of rate matrix moves them much further.
LNL_TOLERANCE = 0.2
ENS_TOLERANCE = 2e-3  # relative
CONSTRAINT_TOLERANCE = 2e-3


@pytest.mark.parametrize("submodel", ["singlent", "trinuc"])
def test_align_cds_writes_filtered_alignment(data_root, submodel):
    out = align_cds.run("22", submodel, data_root)
    aln = load_aligned_seqs(str(out), moltype="dna")
    assert sorted(aln.names) == ["Chimpanzee", "Human", "Orangutan"]
    assert len(aln) % 3 == 0
    assert len(aln) > 0
    assert alnstat(regions.alnstat_path(data_root, "cds", "22", submodel)) == f"{len(aln):.6e}"


def test_filter_noncds_drops_masked_columns_and_gap_flanks_of_introns(data_root):
    # introns arrive with exons and repeats already masked; stage 3 drops those columns, the gaps and their flanks
    (out,) = filter_noncds.run("22", "singlent", data_root, regions=("introns",))
    assert out.name == "singlent_filtered_gapflank_6bpomitted.fa"
    aln = load_aligned_seqs(str(out), moltype="dna")
    text = "".join(str(s) for s in aln.seqs)
    assert "?" not in text and "-" not in text
    # two fragments, each with 20 masked columns, 6 gapped columns and 6 columns on each side of the gap
    assert len(aln) == 2 * (300 - 20 - 6 - 2 * 6)
    assert alnstat(regions.alnstat_path(data_root, "introns", "22", "singlent", 6)) == f"{len(aln):.6e}"
    assert regions.alnstat_path(data_root, "introns", "22", "singlent", 6).name == "singlent_filtered_alnstat_gapflank_6bpomitted.txt"
    # a narrower flank is another file
    (narrow,) = filter_noncds.run("22", "singlent", data_root, regions=("introns",), flank=2)
    assert narrow.name == "singlent_filtered_gapflank_2bpomitted.fa"
    assert len(load_aligned_seqs(str(narrow), moltype="dna")) == 2 * (300 - 20 - 6 - 2 * 2)
    with pytest.raises(ValueError, match="gap flank"):
        filter_noncds.run("22", "singlent", data_root, regions=("introns",), flank=-1)


def test_filter_noncds_trinuc_introns_keeps_whole_motifs(data_root):
    (out,) = filter_noncds.run("22", "trinuc", data_root, regions=("introns",))
    assert out.name == "trinucleotide_filtered_gapflank_6bpomitted.fa"
    aln = load_aligned_seqs(str(out), moltype="dna")
    assert len(aln) > 0 and len(aln) % 3 == 0


def read_stretches(path):
    with open(path, newline="") as lines:
        return list(csv.DictReader(lines))


@pytest.mark.parametrize("submodel", ["singlent", "trinuc"])
def test_filter_noncds_writes_where_the_kept_columns_lie_on_the_genome(data_root, submodel):
    (out,) = filter_noncds.run("22", submodel, data_root, regions=("introns",))
    table = regions.stretches_csv(data_root, "introns", "22", submodel, 6)
    assert table.name == f"{regions.FILTERED_LABEL[submodel]}_stretches_gapflank_6bpomitted.csv"
    rows = read_stretches(table)
    assert list(rows[0]) == list(filter_noncds.STRETCH_COLUMNS)
    filtered = dict(bk.read_fasta(out))["Human"]
    # the stretches follow one another and are the whole file
    at = 0
    for row in rows:
        assert int(row["aln_start"]) == at
        at = int(row["aln_stop"])
        assert at - int(row["aln_start"]) == int(row["genome_stop"]) - int(row["genome_start"]) > 0
    assert at == len(filtered)
    # and the Human bases of each are the bases of its fragment at those positions
    raw = {}
    for path in regions.raw_dir(data_root, "introns", "22").glob("*.fa"):
        name, seq = bk.one_to_one(bk.read_fasta(path), ":")["Human"]
        raw[path.name] = (bk.parse_record_name(name), seq.replace(b"-", b""))
    assert {row["fragment"] for row in rows} == set(raw)
    for row in rows:
        record, seq = raw[row["fragment"]]
        assert int(row["strand"]) == record.strand == 1
        start, stop = int(row["genome_start"]) - record.start, int(row["genome_stop"]) - record.start
        assert filtered[int(row["aln_start"]) : int(row["aln_stop"])] == seq[start:stop]


def test_filter_noncds_places_a_minus_strand_record_and_reports_one_it_cannot_place(tmp_path):
    from tests.conftest import SPECIES, noncds_records, write_fasta

    def named(records, human_name):
        seqs = list(records.values())
        return dict(zip((human_name, *(f"{sp}:22:1-301:1" for sp in SPECIES[1:])), seqs))

    folder = tmp_path / "distalIG" / "alldata_chrm22"
    minus = noncds_records(seed=5)  # 300 columns, a gap of 6 in the orangutan from column 60
    human = next(iter(minus.values()))
    gapped_human = human[:200] + "-" * 4 + human[204:]  # 296 Human bases
    minus = dict(zip(minus, (gapped_human, *list(minus.values())[1:])))
    write_fasta(folder / "minus.fa", named(minus, "homo_sapiens:22:5000-5296:-1"))
    write_fasta(folder / "wrong_length.fa", named(noncds_records(seed=6), "homo_sapiens:22:7000-7999:1"))
    write_fasta(folder / "other_name.fa", named(noncds_records(seed=7), "homo_sapiens:22:scaffold"))

    lines = []
    (out,) = filter_noncds.run("22", "singlent", tmp_path, regions=("distalIG",), report=lines.append)
    rows = read_stretches(regions.stretches_csv(tmp_path, "distalIG", "22", "singlent", 6))
    by_fragment = {}
    for row in rows:
        by_fragment.setdefault(row["fragment"], []).append(row)
    assert set(by_fragment) == {"minus.fa", "wrong_length.fa", "other_name.fa"}

    # the minus record: its first base is the last position of its interval, and the gap of the Human is skipped
    first, second, third = by_fragment["minus.fa"]
    assert [(r["strand"], int(r["genome_start"]), int(r["genome_stop"])) for r in (first, second, third)] == [
        ("-1", 5296 - 54, 5296),  # columns 0-53: the gap of the orangutan starts at 60
        ("-1", 5296 - 194, 5296 - 72),  # columns 72-193: the gap of the Human starts at 200
        ("-1", 5000, 5296 - 206),  # columns 210-299 are Human bases 206-295
    ]
    filtered = dict(bk.read_fasta(out))["Human"]
    bases = gapped_human.replace("-", "").encode()
    for row in by_fragment["minus.fa"]:
        start, stop = 5296 - int(row["genome_stop"]), 5296 - int(row["genome_start"])
        assert filtered[int(row["aln_start"]) : int(row["aln_stop"])] == bases[start:stop]

    # the two that cannot be placed are filtered all the same; their rows have no coordinates
    for fragment in ("wrong_length.fa", "other_name.fa"):
        assert all((r["strand"], r["genome_start"], r["genome_stop"]) == ("", "", "") for r in by_fragment[fragment])
        assert sum(int(r["aln_stop"]) - int(r["aln_start"]) for r in by_fragment[fragment]) == 300 - 6 - 12
    assert len(lines) == 1 and lines[0].startswith("distalIG: 2 fragments have a Human record that cannot be placed")
    assert int(rows[-1]["aln_stop"]) == len(filtered) == (300 - 10 - 24) + 2 * (300 - 6 - 12)


def test_filter_noncds_reports_the_fragments_it_skips(tmp_path):
    # a fragment is kept only if it holds exactly one record of each species; the others are counted by reason
    from tests.conftest import noncds_records, write_fasta

    folder = tmp_path / "distalIG" / "alldata_chrm22"
    kept = noncds_records(seed=5)  # 300 columns, a gap of 6 in the orangutan from column 60
    write_fasta(folder / "kept.fa", kept)
    human_name, chimp_name, orangutan_name = kept
    human = kept[human_name]

    # two Human records: 300 bases in one, 250 unmasked bases and 50 masked ones in the other
    second = "?" * 50 + human[50:]
    write_fasta(folder / "two_humans.fa", {**noncds_records(seed=6), "homo_sapiens:22:9000-9300:1": second})
    six = noncds_records(seed=6)[human_name]
    # no orangutan record: 280 unmasked Human bases, 20 gaps
    seven = noncds_records(seed=7)
    gapped = "-" * 20 + seven[human_name][20:]
    write_fasta(folder / "no_orangutan.fa", {human_name: gapped, chimp_name: seven[chimp_name]})
    # two Human records and no other species: no alignment of the three, so it counts as "no record"
    write_fasta(folder / "humans_only.fa", {human_name: human, "homo_sapiens:22:9000-9300:1": human})

    lines = []
    (out,) = filter_noncds.run("22", "singlent", tmp_path, regions=("distalIG",), report=lines.append)
    rows = read_stretches(regions.stretches_csv(tmp_path, "distalIG", "22", "singlent", 6))
    assert {row["fragment"] for row in rows} == {"kept.fa"}
    assert len(load_aligned_seqs(str(out), moltype="dna")) == 300 - 6 - 12
    bases = lambda seq: sum(seq.count(b) for b in "ACGT")  # noqa: E731
    assert lines == [
        "distalIG: 1 of 4 fragments were skipped because every species has a record in them and one has more than one; "
        f"they hold {bases(six) + bases(second)} unmasked Human bases",
        "distalIG: 2 of 4 fragments were skipped because a species has no record in them; "
        f"they hold {bases(gapped) + 2 * bases(human)} unmasked Human bases",
    ]
    assert bases(second) == 250 and bases(gapped) == 280 and bases(human) == 300


def test_gene_named_intron_fragments_are_refused(tmp_path):
    # the per-gene download used before introns were defined by coordinates must not be filtered as the new class
    from tests.conftest import intron_records, write_fasta

    write_fasta(tmp_path / "introns" / "alldata_chrm22" / "ENSG00000100001.fa", intron_records())
    with pytest.raises(ValueError, match="not named by coordinates"):
        filter_noncds.run("22", "singlent", tmp_path, regions=("introns",))


def test_filter_noncds_two_regions(data_root):
    outs = filter_noncds.run("22", "singlent", data_root, regions=("intergenicAR", "distalIG"))
    for p in outs:
        aln = load_aligned_seqs(str(p), moltype="dna")
        assert "-" not in "".join(str(s) for s in aln.seqs)
        assert 0 < len(aln) <= 600


def test_fit_and_constraint_singlent(data_root):
    filter_noncds.run("22", "singlent", data_root, regions=("intergenicAR", "distalIG"))
    align_cds.run("22", "singlent", data_root)
    pickles = fit.run("22", "singlent", data_root, regions=("intergenicAR", "distalIG", "cds"))
    # the non-cds fits carry the gap flank of their alignment; cds has none
    assert [p.name for p in pickles] == ["singlent_lh_gapflank_6bpomitted.pickle"] * 2 + ["singlent_lh.pickle"]
    for p, lnl in zip(pickles, (-976.0323, -996.1914, -457.3562), strict=True):
        with open(p, "rb") as f:
            result = pickle.load(f)
        assert result.lf.get_rate_matrix_for_edge("Human", calibrated=False).shape == (4, 4)
        assert result.lnL == pytest.approx(lnl, abs=LNL_TOLERANCE)

    ens, cons = constraint.compute(data_root, "singlent", chromosomes=("22",), regions=("distalIG", "cds"))
    assert list(ens["Region"]) == ["IGAR", "distalIG", "distalIG", "cds", "cds"]
    assert list(cons["Region"]) == ["distalIG", "cds"]
    assert cons["Constraint"].notna().all()
    assert list(ens["ENS"]) == pytest.approx([0.00893322, 0.01072938, 0.00881747, 0.01650928, 0.00954811], rel=ENS_TOLERANCE)
    assert list(cons["Constraint"]) == pytest.approx([-0.216832, -0.729062], abs=CONSTRAINT_TOLERANCE)


def test_fit_trinuc_cds_pads_stop_codons(data_root, trinuc_noncds_fits):
    # the intergenicAR fit comes from the trinuc_noncds_fits fixture
    align_cds.run("22", "trinuc", data_root)
    (cds_fit,) = fit.run("22", "trinuc", data_root, regions=("cds",))
    for p, lnl in zip([*trinuc_noncds_fits, cds_fit], (-942.2266, -953.9555, -423.3459), strict=True):
        with open(p, "rb") as f:
            assert pickle.load(f).lnL == pytest.approx(lnl, abs=LNL_TOLERANCE)
    ens, cons = constraint.compute(data_root, "trinuc", chromosomes=("22",), regions=("cds",))
    assert ens.shape == (3, 5)
    assert cons.shape == (1, 3)
    # the neutral ENS, the cds ENS under its own matrix, and under the neutral one with the stop codons padded in
    assert list(ens["ENS"]) == pytest.approx([0.02669938, 0.04940177, 0.02850523], rel=ENS_TOLERANCE)
    assert cons["Constraint"].item() == pytest.approx(-0.733077, abs=CONSTRAINT_TOLERANCE)


def test_quality_branch_ens(data_root, quality_fit, tmp_path):
    # masked_databank, filter_spscore and fit_spscore ran in the quality_fit fixture
    fasta = quality.quality_fasta(data_root, "intergenicAR", "22", regions.QUALITY_WINDOW, regions.QUALITY_THRESHOLD)
    assert quality_fit == quality.quality_pickle(data_root, "intergenicAR", "22", regions.QUALITY_WINDOW, regions.QUALITY_THRESHOLD)
    aln = load_aligned_seqs(str(fasta), moltype="dna")
    assert len(aln) > 0 and len(aln) % 3 == 0

    ens = quality.ens_spscore(data_root, chromosomes=("22",))
    assert list(ens.columns) == quality.ENS_COLUMNS
    assert ens.shape == (1, 6)
    row = ens.iloc[0]
    assert (row["Region"], row["Chromosome"]) == ("IGAR", "22")
    assert (row["window"], row["threshold"]) == (regions.QUALITY_WINDOW, regions.QUALITY_THRESHOLD)
    assert row["aln_length"] == len(aln)
    assert 0 < row["ENS"] < 1

    out = quality.write_ens_spscore(data_root, tmp_path / "tables", chromosomes=("22",))
    assert out.name == "trinuc_ENS_spscore_window60_qualitythreshold0.5.csv"
    assert out.read_text().splitlines()[0] == ",".join(quality.ENS_COLUMNS)

    with pytest.raises(FileNotFoundError):
        quality.ens_spscore(data_root, window=30, chromosomes=("22",))


def narrowed_compute(monkeypatch):
    """``constraint.run`` has no region option and the fixture holds few regions: narrow ``compute``."""
    compute = constraint.compute
    monkeypatch.setattr(constraint, "compute", lambda *args, **kwargs: compute(*args, regions=("distalIG",), **kwargs))


def test_constraint_quality_neutral(data_root, quality_fit, trinuc_noncds_fits, tmp_path, monkeypatch):
    kwargs = {"chromosomes": ("22",), "regions": ("distalIG",)}
    main_ens, main_cons = constraint.compute(data_root, "trinuc", **kwargs)
    ens, cons = constraint.compute(data_root, "trinuc", **kwargs, neutral="quality")
    assert list(ens["Region"]) == ["IGAR", "distalIG", "distalIG"] and list(ens["selfQ"]) == [1, 1, 0]

    # the neutral row is the quality fit: its ENS, and the length of the alignment kept in the pickle
    with open(quality_fit, "rb") as f:
        length = len(pickle.load(f).alignment)
    assert ens.loc[0, "ENS"] == quality.ens_spscore(data_root, chromosomes=("22",))["ENS"].item()
    assert ens.loc[0, "aln_length"] == length and isinstance(ens.loc[0, "aln_length"], int)
    # the region keeps its own stage 4 fit and its alnstat length, which is formatted text
    assert ens.loc[1, "ENS"] == main_ens.loc[1, "ENS"]
    assert ens.loc[1, "aln_length"] == main_ens.loc[1, "aln_length"] and isinstance(ens.loc[1, "aln_length"], str)
    assert isinstance(main_ens.loc[0, "aln_length"], str)
    assert cons.loc[0, "Constraint"] == (ens.loc[2, "ENS"] - ens.loc[1, "ENS"]) / ens.loc[2, "ENS"]

    # On this small fixture the sp_score filter drops nothing, so the two neutral fits are alike.
    # A neutral fit that certainly differs: the fit of distalIG itself, put where the quality fit of
    # another window would be. distalIG measured against itself has no constraint.
    window = 120
    stand_in = regions.quality_pickle(data_root, "intergenicAR", "22", window, regions.QUALITY_THRESHOLD)
    stand_in.write_bytes(regions.fit_pickle(data_root, "distalIG", "22", "trinuc", regions.GAP_FLANK).read_bytes())
    self_ens, self_cons = constraint.compute(data_root, "trinuc", **kwargs, neutral="quality", window=window)
    assert self_ens.loc[0, "ENS"] == self_ens.loc[1, "ENS"] == self_ens.loc[2, "ENS"] == main_ens.loc[1, "ENS"]
    assert self_ens.loc[0, "ENS"] != main_ens.loc[0, "ENS"]
    assert self_cons.loc[0, "Constraint"] == 0 != main_cons.loc[0, "Constraint"]

    with pytest.raises(ValueError, match="trinuc model only"):
        constraint.compute(data_root, "singlent", **kwargs, neutral="quality")
    with pytest.raises(FileNotFoundError):  # no fit for that window
        constraint.compute(data_root, "trinuc", **kwargs, neutral="quality", window=90)

    narrowed_compute(monkeypatch)
    paths = constraint.run(data_root, tmp_path, chromosomes=("22",), neutral="quality")
    assert [p.name for p in paths] == [
        "trinuc_ENS_qualityneutral_window60_qualitythreshold0.5_gapflank_6bpomitted.csv",
        "trinuc_constraint_qualityneutral_window60_qualitythreshold0.5_gapflank_6bpomitted.csv",
        "trinuc_constraint_mean_sem_qualityneutral_window60_qualitythreshold0.5_gapflank_6bpomitted.csv",
    ]
    # ud uobs still reads the quality-neutral table of the filter without a flank: it is not this one
    assert constraint.table_paths(tmp_path, "trinuc", "quality")["constraint"].name == "trinuc_constraint_qualityneutral_window60_qualitythreshold0.5.csv"
    assert not constraint.table_paths(tmp_path, "trinuc", "quality")["constraint"].exists()
    lines = paths[0].read_text().splitlines()
    assert lines[1].endswith(f",{length}")  # the neutral length is written as an integer
    assert "e+" in lines[2].rsplit(",", 1)[1]  # every other length as the alnstat text
    # the mean/SEM table counts a negative constraint as 0
    assert paths[2].read_text().splitlines()[:2] == [",Region,0", f"mean,distalIG,{max(float(cons.loc[0, 'Constraint']), 0.0)!r}"]
    with pytest.raises(ValueError, match="trinuc model only"):
        constraint.run(data_root, tmp_path, submodels=("singlent", "trinuc"), chromosomes=("22",), neutral="quality")


def test_constraint_run_writes_mean_sem_for_the_main_neutral(data_root, trinuc_noncds_fits, tmp_path, monkeypatch):
    narrowed_compute(monkeypatch)
    paths = constraint.run(data_root, tmp_path, submodels=("trinuc",), chromosomes=("22",))
    assert [p.name for p in paths] == [
        "trinuc_ENS_gapflank_6bpomitted.csv",
        "trinuc_constraint_gapflank_6bpomitted.csv",
        "trinuc_constraint_mean_sem_gapflank_6bpomitted.csv",
    ]
    cons = pd.read_csv(paths[1])
    stats = constraint.load_mean_sem(paths[2])
    assert stats.loc["distalIG", "mean"] == max(cons["Constraint"].item(), 0)  # a negative constraint counts as 0
    assert pd.isna(stats.loc["distalIG", "sem"])  # one chromosome: no SEM


def test_constraint_run_without_an_autosome_writes_no_mean_sem(data_root, trinuc_noncds_fits, tmp_path, monkeypatch):
    # the mean/SEM table averages chromosomes 1-22: a run of X alone has nothing to average
    compute = constraint.compute

    def as_x(*args, **kwargs):
        ens, cons = compute(data_root, "trinuc", chromosomes=("22",), regions=("distalIG",))
        return ens.assign(Chromosome="X"), cons.assign(Chromosome="X")

    monkeypatch.setattr(constraint, "compute", as_x)
    paths = constraint.run(data_root, tmp_path, submodels=("trinuc",), chromosomes=("X",))
    assert [p.name for p in paths] == ["trinuc_ENS_gapflank_6bpomitted.csv", "trinuc_constraint_gapflank_6bpomitted.csv"]
    assert not list(tmp_path.glob("*mean_sem*"))


def test_constraint_reads_the_fits_of_its_flank(data_root, trinuc_noncds_fits, tmp_path):
    # the fixture holds the fits of the default flank only: another flank has no fit to read
    with pytest.raises(FileNotFoundError, match="gapflank_2bpomitted"):
        constraint.compute(data_root, "trinuc", chromosomes=("22",), regions=("distalIG",), flank=2)
    assert [p.name for p in trinuc_noncds_fits] == ["trinucleotide_lh_gapflank_6bpomitted.pickle"] * 2
    paths = constraint.table_paths(tmp_path, "trinuc", flank=2)
    assert paths["mean_sem"].name == "trinuc_constraint_mean_sem_gapflank_2bpomitted.csv"
