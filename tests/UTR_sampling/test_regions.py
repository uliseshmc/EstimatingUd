"""The coordinate-defined classes (utr5, utr3, introns) are ordinary non-cds regions."""

from pathlib import Path

import pytest

from estimating_ud import apps, regions

OLD_NAMES = ("introns5UTR", "introns3UTR", "introns_nonUTR")


def test_genic_regions_are_registered_as_noncds_regions():
    assert regions.GENIC_REGIONS == ["utr5", "utr3", "introns"]
    for name in regions.GENIC_REGIONS:
        assert name in regions.REGIONS
        assert name in regions.NONCDS_REGIONS
        assert name in regions.CONSTRAINT_REGIONS
        assert regions.raw_dir(Path("/data"), name, "22") == Path("/data") / name / "alldata_chrm22"
    assert len(regions.REGIONS) == 10 and len(set(regions.REGIONS)) == 10


def test_intergenic_rna_is_a_region_of_the_constraint_and_of_both_u_t():
    # stages 3 to 5 take it from these lists, and both U_T take the nine of CONSTRAINT_REGION_LABELS
    # (by_chromosome.mutability.Sites.ut_regions, tests/by_chromosome/test_summary_tables.py). There is no list of eight any more.
    name = "intergenic_RNA"
    assert regions.REGIONS[-1] == regions.NONCDS_REGIONS[-1] == regions.CONSTRAINT_REGIONS[-1] == name
    assert name in regions.COORDINATE_NAMED_REGIONS
    assert not hasattr(regions, "REGION_LABELS") and not hasattr(regions, "FIGURE_REGIONS")
    assert list(regions.CONSTRAINT_REGION_LABELS)[-1] == name and len(regions.CONSTRAINT_REGION_LABELS) == 9
    assert sorted(regions.CONSTRAINT_REGION_LABELS) == sorted(regions.CONSTRAINT_REGIONS)
    assert regions.CONSTRAINT_REGION_LABELS[name] == "Intergenic RNA"
    assert regions.NEUTRAL_REGION not in regions.CONSTRAINT_REGION_LABELS
    # its files carry the gap-flank label like those of every non-cds region
    assert regions.filtered_fasta(Path("/data"), name, "22", "trinuc", 6) == (
        Path("/data") / name / "chrm22" / "trinucleotide_filtered_gapflank_6bpomitted.fa"
    )
    assert regions.fit_pickle(Path("/data"), name, "22", "singlent", 6).name == "singlent_lh_gapflank_6bpomitted.pickle"


def test_old_cut_at_mask_classes_are_gone():
    assert not set(OLD_NAMES) & set(regions.REGIONS)
    assert not hasattr(regions, "INTRON_REGIONS")
    for name in ("sample_UTR5", "sample_UTR3", "removeUTRs_fromintrons"):
        assert not hasattr(apps, name)


def test_coordinate_named_fragments_are_accepted(tmp_path):
    folder = tmp_path / "utr5" / "alldata_chrm22"
    folder.mkdir(parents=True)
    for name in ("homo_sapiens-22-100-150.fa", "homo_sapiens-22-18605814-18606514-1.fa", "homo_sapiens-X-5-9.fa"):
        (folder / name).write_text(">x\nA\n")
    regions.check_coordinate_named(folder, "utr5")


def test_gene_named_fragments_are_refused_for_coordinate_named_regions_only(tmp_path):
    folder = tmp_path / "raw"
    folder.mkdir()
    (folder / "homo_sapiens-22-100-150.fa").write_text(">x\nA\n")
    (folder / "ENSG00000100345.fa").write_text(">x\nA\n")
    assert regions.COORDINATE_NAMED_REGIONS == ["utr5", "utr3", "introns", "intronsAR", "intergenic_RNA"]
    for name in regions.COORDINATE_NAMED_REGIONS:
        with pytest.raises(ValueError, match="ENSG00000100345.fa"):
            regions.check_coordinate_named(folder, name)
    regions.check_coordinate_named(folder, "distalIG")  # the other regions are not checked
    regions.check_coordinate_named(tmp_path / "missing", "introns")  # nothing to refuse
