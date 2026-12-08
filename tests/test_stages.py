"""End-to-end run of the stages on the synthetic data root (chromosome 22 only)."""

import pickle

import pandas as pd
import pytest
from cogent3 import load_aligned_seqs, load_unaligned_seqs

from estimating_ud import regions
from estimating_ud.stages import align_cds, constraint, filter_noncds, fit, human_seq, quality


def alnstat(path):
    return constraint.parse_alignment_length(path.read_text())


@pytest.mark.parametrize("submodel", ["singlent", "trinuc"])
def test_align_cds_writes_filtered_alignment(data_root, submodel):
    out = align_cds.run("22", submodel, data_root)
    aln = load_aligned_seqs(str(out), moltype="dna")
    assert sorted(aln.names) == ["Chimpanzee", "Human", "Orangutan"]
    assert len(aln) % 3 == 0
    assert len(aln) > 0
    assert alnstat(regions.alnstat_path(data_root, "cds", "22", submodel)) == f"{len(aln):.6e}"


def test_filter_noncds_drops_masked_columns_of_introns(data_root):
    # introns arrive with exons and repeats already masked; stage 3 only has to drop those columns
    (out,) = filter_noncds.run("22", "singlent", data_root, regions=("introns",))
    aln = load_aligned_seqs(str(out), moltype="dna")
    text = "".join(str(s) for s in aln.seqs)
    assert "?" not in text and "-" not in text
    assert len(aln) == 2 * (300 - 20 - 6)  # two fragments, each with 20 masked and 6 gapped columns


def test_filter_noncds_trinuc_introns_keeps_whole_motifs(data_root):
    (out,) = filter_noncds.run("22", "trinuc", data_root, regions=("introns",))
    aln = load_aligned_seqs(str(out), moltype="dna")
    assert len(aln) > 0 and len(aln) % 3 == 0


def test_gene_named_intron_fragments_are_refused(tmp_path):
    # the per-gene download used before introns were defined by coordinates must not be filtered as the new class
    from tests.conftest import intron_records, write_fasta

    write_fasta(tmp_path / "introns" / "alldata_chrm22" / "ENSG00000100001.fa", intron_records())
    with pytest.raises(ValueError, match="not named by coordinates"):
        filter_noncds.run("22", "singlent", tmp_path, regions=("introns",))
    with pytest.raises(ValueError, match="not named by coordinates"):
        human_seq.run("22", tmp_path, regions=("introns",))


def test_filter_noncds_two_regions(data_root):
    outs = filter_noncds.run("22", "singlent", data_root, regions=("intergenicAR", "distalIG"))
    for p in outs:
        aln = load_aligned_seqs(str(p), moltype="dna")
        assert "-" not in "".join(str(s) for s in aln.seqs)
        assert 0 < len(aln) <= 600


def test_human_seq_concatenates(data_root):
    outs = human_seq.run("22", data_root, regions=("cds", "introns", "intergenicAR"))
    for p in outs:
        seq = load_unaligned_seqs(str(p), moltype="dna").seqs["Human"]
        assert len(seq) > 0
        assert "?" not in str(seq) or p.parent.parent.name == "cds"


def test_fit_and_constraint_singlent(data_root):
    filter_noncds.run("22", "singlent", data_root, regions=("intergenicAR", "distalIG"))
    align_cds.run("22", "singlent", data_root)
    pickles = fit.run("22", "singlent", data_root, regions=("intergenicAR", "distalIG", "cds"))
    for p in pickles:
        with open(p, "rb") as f:
            result = pickle.load(f)
        assert result.lf.get_rate_matrix_for_edge("Human", calibrated=False).shape == (4, 4)

    ens, cons = constraint.compute(data_root, "singlent", chromosomes=("22",), regions=("distalIG", "cds"))
    assert list(ens["Region"]) == ["IGAR", "distalIG", "distalIG", "cds", "cds"]
    assert list(cons["Region"]) == ["distalIG", "cds"]
    assert cons["Constraint"].notna().all()


def test_fit_trinuc_cds_pads_stop_codons(data_root, trinuc_noncds_fits):
    # the intergenicAR fit comes from the trinuc_noncds_fits fixture
    align_cds.run("22", "trinuc", data_root)
    fit.run("22", "trinuc", data_root, regions=("cds",))
    ens, cons = constraint.compute(data_root, "trinuc", chromosomes=("22",), regions=("cds",))
    assert ens.shape == (3, 5)
    assert cons.shape == (1, 3)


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
    stand_in.write_bytes(regions.fit_pickle(data_root, "distalIG", "22", "trinuc").read_bytes())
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
        "trinuc_ENS_qualityneutral_window60_qualitythreshold0.5.csv",
        "trinuc_constraint_qualityneutral_window60_qualitythreshold0.5.csv",
        "trinuc_constraint_mean_sem_qualityneutral_window60_qualitythreshold0.5.csv",
    ]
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
    assert [p.name for p in paths] == ["trinuc_ENS.csv", "trinuc_constraint.csv", "trinuc_constraint_mean_sem.csv"]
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
    assert [p.name for p in paths] == ["trinuc_ENS.csv", "trinuc_constraint.csv"]
    assert not (tmp_path / "trinuc_constraint_mean_sem.csv").exists()
