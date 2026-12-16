"""The tables computed after stage 5: mean/SEM, mutation rates and U_T (``ud mutability``), U_obs (``ud uobs``).

Everything runs on hand-written count and constraint tables; no model is fitted here.
"""

import random

import numpy as np
import pandas as pd
import pytest
from click.testing import CliRunner

from estimating_ud import blocks_sitesin_trinucmodel, cli, oman_model, regions, triplet_coords, triplet_counts
from estimating_ud.cli import main
from estimating_ud.stages import constraint, mutability, uobs

TRINUCLEOTIDES = list(triplet_counts.TRINUCLEOTIDES)
ALL_REGIONS = list(triplet_coords.REGIONS)
N_BLOCKS = 3
# the two sets of positions the trinucleotides are counted on
WG, SM = "wholegenome", "sitesin_trinucmodel"
SM_REGIONS = list(blocks_sitesin_trinucmodel.REGIONS)


def write_triplets(data_root, chrm, seed=0, region_order=None, triplets_off_by=0, sites=WG):
    """A count table of ``sites`` for one chromosome with random counts; returns {region: counts}.

    Whole genome: ``human_triplets/chrm<chr>.csv``, the eleven regions of ``triplet_coords``. Sites in the trinucleotide model:
    ``human_triplets_sitesin_trinucmodel/chrm<chr>.csv``, eight regions and an ``n_fragments`` column.
    """
    rng = random.Random(f"{seed}-{chrm}-{sites}")
    spec = mutability.sites_of(sites)
    path = spec.counts_csv(data_root, chrm)
    path.parent.mkdir(parents=True, exist_ok=True)
    extra = ["n_fragments"] if sites == SM else []
    lines = [",".join(["Region", "Chromosome", *extra, "n_blocks", "length", "n_triplets", *TRINUCLEOTIDES])]
    counts = {}
    for region in region_order or spec.regions:
        counts[region] = [rng.randrange(1, 500) for _ in TRINUCLEOTIDES]
        n_triplets = sum(counts[region])
        # every block is two bases longer than the number of its trinucleotides
        row = [region, chrm, *([2] if extra else []), N_BLOCKS, n_triplets + 2 * N_BLOCKS, n_triplets + triplets_off_by, *counts[region]]
        lines.append(",".join(str(x) for x in row))
    path.write_text("\n".join(lines) + "\n")
    return counts


def write_constraint(tables_dir, chromosomes, negative=("intronsAR", "2"), skip=None):
    """A quality-neutral constraint table for the eight regions; one value negative, ``skip`` left out."""
    rng = random.Random(7)
    rows = []
    for chrm in chromosomes:
        for region in constraint_regions_with_ut():
            if (region, chrm) == skip:
                continue
            value = -0.02 if (region, chrm) == negative else rng.uniform(0.01, 0.7)
            rows.append({"Region": region, "Chromosome": chrm, "Constraint": value})
    path = constraint.table_paths(tables_dir, "trinuc", "quality")["constraint"]
    path.parent.mkdir(parents=True, exist_ok=True)
    table = pd.DataFrame(rows)
    table.to_csv(path, index=False)
    return table


def constraint_regions_with_ut():
    """The regions of ``regions.CONSTRAINT_REGIONS`` that the U_T tables count, in its order: all but intergenic_RNA."""
    return [region for region in regions.CONSTRAINT_REGIONS if region in regions.FIGURE_REGIONS]


def test_region_vocabularies():
    # intergenic_RNA has a constraint and no U_T yet, so it is in no U_T or U_obs table
    assert sorted([*regions.FIGURE_REGIONS, "intergenic_RNA"]) == sorted(regions.CONSTRAINT_REGIONS)
    assert len(constraint_regions_with_ut()) == 8
    assert set(regions.FIGURE_REGIONS) < set(ALL_REGIONS)
    assert regions.AUTOSOMES == [str(i) for i in range(1, 23)]


def test_oman_model():
    model = oman_model.relative_mutability()
    assert set(model) == set(TRINUCLEOTIDES)
    assert np.isclose(sum(model.values()) / 64, 1)
    # every entry: a rate and the shares of the three changes of the middle base
    for motif, (rate, shares) in oman_model.MUTABILITY_MODEL.items():
        assert rate > 0 and len(shares) == 3 and np.isclose(sum(shares.values()), 1)
        assert all(m[0] == motif[0] and m[2] == motif[2] and m[1] != motif[1] for m in shares)


def test_persite_mu_is_the_value_the_tables_were_computed_with():
    # 1.34 * 10**-8 and the literal 1.34e-8 differ in the last place; the tables use the product
    assert mutability.PERSITE_MU == 1.34 * 10 ** (-8)
    assert repr(mutability.PERSITE_MU) == "1.3400000000000001e-08"


def test_mean_sem_layout_and_reader(tmp_path):
    table = pd.DataFrame(
        {
            "Region": ["cds", "cds", "utr5", "utr5", "cds"],
            "Chromosome": ["1", "2", "1", "2", "X"],
            "Constraint": [0.6, 0.7, 0.1, 0.3, 0.8],
        }
    )
    stats = constraint.mean_sem(table)
    assert np.isclose(stats["mean", "cds"], 0.7) and np.isclose(stats["mean", "utr5"], 0.2)
    assert np.isclose(stats["sem", "utr5"], 0.1)

    path = tmp_path / "x_mean_sem.csv"
    constraint.write_mean_sem(stats, path)
    lines = path.read_text().splitlines()
    assert lines[0] == ",Region,0"
    assert [line.split(",")[:2] for line in lines[1:]] == [["mean", "cds"], ["mean", "utr5"], ["sem", "cds"], ["sem", "utr5"]]

    read = constraint.load_mean_sem(path)
    assert list(read.columns) == ["mean", "sem"] and list(read.index) == ["cds", "utr5"]
    assert read.loc["cds", "mean"] == stats["mean", "cds"] and read.loc["utr5", "sem"] == stats["sem", "utr5"]


def test_constraint_summaries_use_chromosomes_1_to_22_and_no_negative_value():
    table = pd.DataFrame(
        {
            "Region": ["cds", "cds", "cds", "intronsAR", "intronsAR", "intronsAR"],
            "Chromosome": ["1", "2", "X", "1", "2", "X"],
            "Constraint": [0.6, 0.7, 0.2, -0.02, 0.1, 0.3],
        }
    )
    used = constraint.used_constraint(table)
    assert list(used["Chromosome"]) == ["1", "2", "1", "2"]  # X is left out
    assert list(used["Constraint"]) == [0.6, 0.7, -0.02, 0.1]  # kept as computed
    assert list(used["Constraint_used"]) == [0.6, 0.7, 0.0, 0.1]
    assert "Constraint_used" not in table  # the table given is not changed

    stats = constraint.constraint_mean_sem(table)
    assert np.isclose(stats["mean", "cds"], 0.65) and np.isclose(stats["mean", "intronsAR"], 0.05)
    assert np.isclose(stats["sem", "intronsAR"], 0.05)
    # a table read without a text Chromosome column (no X in it) gives the same
    numeric = table[table["Chromosome"] != "X"].astype({"Chromosome": int})
    assert constraint.constraint_mean_sem(numeric).equals(stats)
    assert constraint.constraint_mean_sem(table[table["Chromosome"] == "X"]).empty


def test_neutral_table_names(tmp_path):
    main_paths = constraint.table_paths(tmp_path, "trinuc")
    assert [p.name for p in main_paths.values()] == ["trinuc_ENS.csv", "trinuc_constraint.csv", "trinuc_constraint_mean_sem.csv"]
    quality_paths = constraint.table_paths(tmp_path, "trinuc", "quality", 60, 0.5)
    assert [p.name for p in quality_paths.values()] == [
        "trinuc_ENS_qualityneutral_window60_qualitythreshold0.5.csv",
        "trinuc_constraint_qualityneutral_window60_qualitythreshold0.5.csv",
        "trinuc_constraint_mean_sem_qualityneutral_window60_qualitythreshold0.5.csv",
    ]
    with pytest.raises(ValueError, match="trinuc model only"):
        constraint.table_paths(tmp_path, "singlent", "quality")
    with pytest.raises(ValueError, match="neutral must be"):
        constraint.table_paths(tmp_path, "trinuc", "spscore")


def test_mutability_table(tmp_path):
    counts = {chrm: write_triplets(tmp_path, chrm) for chrm in ("1", "2")}
    table = mutability.mutability_table(tmp_path, WG, chromosomes=("1", "2"))
    assert list(table.columns) == mutability.MUTABILITY_COLUMNS
    assert list(table["Region"]) == ALL_REGIONS * 2
    assert list(table["Chromosome"]) == ["1"] * len(ALL_REGIONS) + ["2"] * len(ALL_REGIONS)

    model = oman_model.relative_mutability()
    weights = np.array([model[k] for k in TRINUCLEOTIDES])
    for row in table.itertuples():
        n = np.array(counts[row.Chromosome][row.Region])
        assert row.numb_motifs == n.sum()
        assert row.numb_sites == n.sum() + 2 * N_BLOCKS  # the length, not the number of trinucleotides
        assert np.isclose(row.sitesTimesMutability, (n * weights).sum(), rtol=1e-13)
        assert np.isclose(row.mean_mutability, (n * weights).sum() / n.sum(), rtol=1e-13)


def test_mutability_table_refuses_a_table_it_does_not_understand(tmp_path):
    write_triplets(tmp_path, "1", region_order=ALL_REGIONS[::-1])
    with pytest.raises(ValueError, match="one row per region"):
        mutability.mutability_table(tmp_path, WG, chromosomes=("1",))
    write_triplets(tmp_path, "2", triplets_off_by=1)
    with pytest.raises(ValueError, match="n_triplets"):
        mutability.mutability_table(tmp_path, WG, chromosomes=("2",))
    with pytest.raises(FileNotFoundError):
        mutability.mutability_table(tmp_path, WG, chromosomes=("3",))


def test_mutation_rates_average_to_persite_mu_over_all_counted_regions(tmp_path):
    for chrm in ("1", "2"):
        write_triplets(tmp_path, chrm)
    table = mutability.mutability_table(tmp_path, WG, chromosomes=("1", "2"))
    rates = mutability.mutation_rates(table)
    assert len(rates) == 2 * len(ALL_REGIONS) and "UT" not in table.columns  # the input is not changed
    weighted = (rates["mean_mutation_rate"] * rates["numb_sites"]).sum() / rates["numb_sites"].sum()
    assert np.isclose(weighted, mutability.PERSITE_MU, rtol=1e-12)
    assert np.allclose(rates["UT"], 2 * rates["mean_mutation_rate"] * rates["numb_sites"], rtol=1e-15)
    # one constant for every row
    assert np.allclose(rates["mean_mutation_rate"] / rates["mean_mutability"], mutability.normalizer_constant(table), rtol=1e-12)

    eight = mutability.figure_regions(rates)
    assert len(eight) == 16 and set(eight["Region"]) == set(regions.FIGURE_REGIONS)
    with pytest.raises(ValueError, match="on every chromosome"):
        mutability.figure_regions(rates[~((rates["Region"] == "cds") & (rates["Chromosome"] == "2"))])


def test_mutability_run_writes_the_five_tables(tmp_path):
    data_root, tables = tmp_path / "data", tmp_path / "tables"
    for chrm in ("1", "2"):
        write_triplets(data_root, chrm)
    paths = mutability.run(data_root, tables, WG, chromosomes=("1", "2"))
    assert [p.name for p in paths] == [
        "mutability_motiflength3_UTwholegenome.csv",
        "average_mutrates_motiflength3_mean_sem_UTwholegenome.csv",
        "UT_perregion_perchromosome_motiflength3_UTwholegenome.csv",
        "UT_perregion_motiflength3_UTwholegenome.csv",
        "length_perregion_UTwholegenome.csv",
    ]
    header = {p.name.split("_motiflength3")[0].split("_UTwholegenome")[0]: p.read_text().splitlines()[0] for p in paths}
    assert header == {
        "mutability": "Region,Chromosome,sitesTimesMutability,mean_mutability,numb_motifs,numb_sites",
        "average_mutrates": ",Region,0",
        "UT_perregion_perchromosome": "Region,Chromosome,mean_mutation_rate,numb_sites,UT",
        "UT_perregion": ",Region,UT,UT_fraction",  # the first column is a row number
        "length_perregion": ",Region,total_numb_sites,fraction_of_total_sites",
    }

    by = dict(zip(mutability.table_paths(tables, WG), paths))
    perchromosome = pd.read_csv(by["ut_perchromosome"], dtype={"Chromosome": str})
    assert len(perchromosome) == 16 and set(perchromosome["Region"]) == set(regions.FIGURE_REGIONS)
    ut = pd.read_csv(by["ut_perregion"], index_col=0)
    lengths = pd.read_csv(by["length_perregion"], index_col=0)
    assert list(ut["Region"]) == sorted(regions.FIGURE_REGIONS) == list(lengths["Region"])
    assert np.isclose(ut["UT_fraction"].sum(), 1) and np.isclose(lengths["fraction_of_total_sites"].sum(), 1)
    assert np.allclose(ut.set_index("Region")["UT"], perchromosome.groupby("Region")["UT"].sum())
    assert (lengths.set_index("Region")["total_numb_sites"] == perchromosome.groupby("Region")["numb_sites"].sum()).all()
    rates = constraint.load_mean_sem(by["mutrate_mean_sem"])
    assert np.allclose(rates["mean"], perchromosome.groupby("Region")["mean_mutation_rate"].mean())


@pytest.fixture
def tables(tmp_path):
    """A tables folder holding the ``ud mutability`` tables of chromosomes 1 and 2."""
    for chrm in ("1", "2"):
        write_triplets(tmp_path / "data", chrm)
    mutability.run(tmp_path / "data", tmp_path / "tables", WG, chromosomes=("1", "2"))
    return tmp_path / "tables"


def test_uobs_tables(tables):
    constraint_table = write_constraint(tables, chromosomes=("1", "2", "X"))  # X is in the constraint table only
    paths = uobs.run(tables, WG, chromosomes=("1", "2"))
    assert [p.name for p in paths] == [
        "Uobs_perregion_perchromosome_UTwholegenome.csv",
        "Uobs_perregion_UTwholegenome.csv",
        "Uobs_summary_UTwholegenome.csv",
    ]
    perchromosome = pd.read_csv(paths[0], dtype={"Chromosome": str})
    perregion = pd.read_csv(paths[1])
    summary = pd.read_csv(paths[2])

    assert list(perchromosome.columns) == uobs.PERCHROMOSOME_COLUMNS
    assert len(perchromosome) == 16 and set(perchromosome["Chromosome"]) == {"1", "2"}
    # same order as the constraint table
    kept = constraint_table[constraint_table["Chromosome"] != "X"]
    assert list(zip(perchromosome["Region"], perchromosome["Chromosome"])) == list(zip(kept["Region"], kept["Chromosome"]))
    # a negative constraint is kept as it was, used as 0, and gives no U_obs
    negative = perchromosome[perchromosome["Constraint"] < 0]
    assert len(negative) == 1 and negative["Region"].item() == "intronsAR" and negative["Chromosome"].item() == "2"
    assert negative["Constraint_used"].item() == 0 and negative["Uobs"].item() == 0
    assert (perchromosome["Uobs"] == perchromosome["Constraint_used"] * perchromosome["UT"]).all()

    assert list(perregion.columns) == [
        "Region", "Constraint", "total_numb_sites", "fraction_of_total_sites", "UT", "UT_fraction",
        "Mut_rates", "Udregion", "Udregion_fraction",
    ]  # fmt: skip
    assert list(perregion["Region"]) == sorted(regions.FIGURE_REGIONS)
    grouped = perchromosome.groupby("Region")
    assert np.allclose(perregion["Udregion"], grouped["Uobs"].sum())
    assert np.allclose(perregion["Constraint"], grouped["Constraint_used"].mean())
    # the mean constraint is the one in the mean/SEM table of ud constraint: X left out, the negative value at 0
    stats = constraint.constraint_mean_sem(constraint_table)
    assert list(perregion["Constraint"]) == list(stats["mean"][perregion["Region"]])
    assert np.isclose(perregion["Udregion_fraction"].sum(), 1)
    # Udregion is the sum of the products per chromosome, not the product of the mean constraint and the summed U_T
    assert not np.allclose(perregion["Udregion"], perregion["Constraint"] * perregion["UT"])

    assert list(summary.columns) == uobs.SUMMARY_COLUMNS and len(summary) == 1
    row = summary.iloc[0]
    assert np.isclose(row["Uobs"], perchromosome["Uobs"].sum())
    all_regions = pd.read_csv(mutability.table_paths(tables, WG)["mutability"])
    assert row["sites_constraint_estimate"] == all_regions["numb_sites"].sum()
    assert row["total_numb_sites"] == perregion["total_numb_sites"].sum() < row["sites_constraint_estimate"]
    assert np.isclose(row["fraction_of_sites_constraint_estimate"], row["total_numb_sites"] / row["sites_constraint_estimate"])
    assert np.isclose(row["fraction_of_haploid_genome"], row["total_numb_sites"] / 3.2e9)
    assert np.isclose(row["UT"], perchromosome["UT"].sum()) and np.isclose(row["UT"], perregion["UT"].sum())
    genic = perregion[perregion["Region"].isin(["intronsAR", "introns", "utr3", "utr5"])]
    assert np.isclose(row["Udregion_fraction_genic_noncoding"], genic["Udregion_fraction"].sum())


def test_uobs_needs_every_region_and_chromosome(tables):
    write_constraint(tables, chromosomes=("1", "2"), skip=("utr5", "2"))
    with pytest.raises(ValueError, match="8 regions x 2 chromosomes"):
        uobs.run(tables, WG, chromosomes=("1", "2"))
    # the U_T tables hold chromosomes 1 and 2 only
    write_constraint(tables, chromosomes=("1", "2", "3"))
    with pytest.raises(ValueError, match="8 regions x 3 chromosomes"):
        uobs.run(tables, WG, chromosomes=("1", "2", "3"))


def test_uobs_names_the_missing_table(tables):
    with pytest.raises(FileNotFoundError, match="ud constraint --neutral quality"):
        uobs.run(tables, WG, chromosomes=("1", "2"))
    write_constraint(tables, chromosomes=("1", "2"))
    with pytest.raises(FileNotFoundError):
        uobs.run(tables, WG, window=30, chromosomes=("1", "2"))  # no constraint table for that window


def test_mutability_and_uobs_commands(tmp_path):
    data_root, results = tmp_path / "data", tmp_path / "results"
    for chrm in regions.AUTOSOMES:
        write_triplets(data_root, chrm)
    runner = CliRunner()
    result = runner.invoke(main, ["mutability", "--data-root", str(data_root), "--results-dir", str(results)])
    assert result.exit_code == 0, result.output
    assert len(result.output.splitlines()) == 5

    write_constraint(results / "tables", chromosomes=regions.CHROMOSOMES_NO_Y)
    result = runner.invoke(main, ["uobs", "--results-dir", str(results)])
    assert result.exit_code == 0, result.output
    lines = result.output.splitlines()
    assert len(lines) == 4 and lines[-1].startswith("U_obs: ")
    perchromosome = pd.read_csv(results / "tables" / "Uobs_perregion_perchromosome_UTwholegenome.csv", dtype={"Chromosome": str})
    assert len(perchromosome) == 8 * 22 and "X" not in set(perchromosome["Chromosome"])
    assert float(lines[-1].split(": ")[1]) == perchromosome["Uobs"].sum()


# ---- the two sets of sites: U_T across the whole genome and U_T on the sites in the trinucleotide model


def test_sites_vocabulary():
    assert list(mutability.SITES) == [WG, SM] == list(cli.SITES_CHOICES)
    whole, model = mutability.sites_of(WG), mutability.sites_of(SM)
    assert (whole.label, model.label) == ("UTwholegenome", "sitesin_trinucmodel")
    assert list(whole.regions) == ALL_REGIONS and len(whole.regions) == 11
    assert list(model.regions) == SM_REGIONS and sorted(model.regions) == sorted(regions.FIGURE_REGIONS)
    assert whole.counts_csv("d", "3") != model.counts_csv("d", "3")
    assert uobs.counts_other_regions(WG) and not uobs.counts_other_regions(SM)
    # there is no default: a table is never read or named without saying which sites are meant
    for function in (mutability.table_paths, uobs.table_paths):
        with pytest.raises(TypeError):
            function("tables")
        with pytest.raises(ValueError, match="sites must be one of wholegenome, sitesin_trinucmodel"):
            function("tables", "UTwholegenome")
    with pytest.raises(TypeError):
        mutability.run("data", "tables")
    with pytest.raises(TypeError):
        uobs.run("tables")
    assert not hasattr(mutability, "LABEL")


def test_no_table_of_one_set_of_sites_has_the_name_of_a_table_of_the_other(tmp_path):
    names = {}
    for sites in (WG, SM):
        paths = [*mutability.table_paths(tmp_path, sites).values(), *uobs.table_paths(tmp_path, sites).values()]
        names[sites] = {p.name for p in paths}
        assert len(names[sites]) == 8
    assert not names[WG] & names[SM]
    assert all(name.endswith("_UTwholegenome.csv") for name in names[WG])
    assert all(name.endswith("_sitesin_trinucmodel.csv") for name in names[SM])
    assert uobs.comparison_path(tmp_path).name == "UT_methods_comparison_sitesin_trinucmodel.csv"


def test_mutability_of_the_sites_in_the_trinucleotide_model(tmp_path):
    data_root, tables = tmp_path / "data", tmp_path / "tables"
    counts = {chrm: write_triplets(data_root, chrm, sites=SM) for chrm in ("1", "2")}
    table = mutability.mutability_table(data_root, SM, chromosomes=("1", "2"))
    assert list(table["Region"]) == SM_REGIONS * 2  # eight regions: no intergenicAR, no other
    model = oman_model.relative_mutability()
    weights = np.array([model[k] for k in TRINUCLEOTIDES])
    for row in table.itertuples():
        n = np.array(counts[row.Chromosome][row.Region])
        assert row.numb_sites == n.sum() + 2 * N_BLOCKS
        assert np.isclose(row.mean_mutability, (n * weights).sum() / n.sum(), rtol=1e-13)

    # the constant is taken over the eight regions themselves: their mean rate is 1.34e-8
    rates = mutability.mutation_rates(table)
    weighted = (rates["mean_mutation_rate"] * rates["numb_sites"]).sum() / rates["numb_sites"].sum()
    assert np.isclose(weighted, mutability.PERSITE_MU, rtol=1e-12, atol=0)
    assert len(mutability.figure_regions(rates)) == 16

    paths = mutability.run(data_root, tables, SM, chromosomes=("1", "2"))
    assert [p.name for p in paths] == [
        "mutability_motiflength3_sitesin_trinucmodel.csv",
        "average_mutrates_motiflength3_mean_sem_sitesin_trinucmodel.csv",
        "UT_perregion_perchromosome_motiflength3_sitesin_trinucmodel.csv",
        "UT_perregion_motiflength3_sitesin_trinucmodel.csv",
        "length_perregion_sitesin_trinucmodel.csv",
    ]
    assert sorted(p.name for p in tables.iterdir()) == sorted(p.name for p in paths)  # nothing else is written
    perchromosome = pd.read_csv(paths[2], dtype={"Chromosome": str})
    assert np.isclose(perchromosome["UT"].sum(), 2 * mutability.PERSITE_MU * perchromosome["numb_sites"].sum(), rtol=1e-12, atol=0)


def test_mutability_reads_the_count_tables_of_its_own_sites_only(tmp_path):
    data_root = tmp_path / "data"
    write_triplets(data_root, "1")  # whole genome only
    with pytest.raises(FileNotFoundError, match="human_triplets_sitesin_trinucmodel/chrm1.csv is missing: run ud triplets-sitesin-trinucmodel --chrm 1"):
        mutability.run(data_root, tmp_path / "tables", SM, chromosomes=("1",))
    assert not (tmp_path / "tables").exists()
    # a table of the other sites under the name of these is refused: it holds other regions
    write_triplets(data_root, "1", sites=SM, region_order=ALL_REGIONS)
    with pytest.raises(ValueError, match="one row per region"):
        mutability.mutability_table(data_root, SM, chromosomes=("1",))


@pytest.fixture
def both_tables(tmp_path):
    """A tables folder with the ``ud mutability`` tables of both sets of sites and a constraint table."""
    for chrm in ("1", "2"):
        write_triplets(tmp_path / "data", chrm)
        write_triplets(tmp_path / "data", chrm, sites=SM)
    for sites in (WG, SM):
        mutability.run(tmp_path / "data", tmp_path / "tables", sites, chromosomes=("1", "2"))
    write_constraint(tmp_path / "tables", chromosomes=("1", "2", "X"))
    return tmp_path / "tables"


def test_uobs_never_uses_the_u_t_of_the_other_sites(tables):
    # ``tables`` holds the whole-genome tables only, and a constraint table
    write_constraint(tables, chromosomes=("1", "2"))
    before = sorted(p.name for p in tables.iterdir())
    with pytest.raises(FileNotFoundError, match=r"_sitesin_trinucmodel.csv is missing: run .* ud mutability --sites sitesin_trinucmodel"):
        uobs.run(tables, SM, chromosomes=("1", "2"))
    assert sorted(p.name for p in tables.iterdir()) == before  # nothing was written
    result = CliRunner().invoke(main, ["uobs", "--sites", SM, "--results-dir", str(tables.parent)])
    assert result.exit_code != 0 and isinstance(result.exception, FileNotFoundError)
    assert not list(tables.glob("Uobs_*_sitesin_trinucmodel.csv"))


def test_uobs_of_the_sites_in_the_trinucleotide_model(both_tables):
    whole = [pd.read_csv(p) for p in uobs.run(both_tables, WG, chromosomes=("1", "2"))]
    paths = uobs.run(both_tables, SM, chromosomes=("1", "2"))
    assert [p.name for p in paths] == [
        "Uobs_perregion_perchromosome_sitesin_trinucmodel.csv",
        "Uobs_perregion_sitesin_trinucmodel.csv",
        "Uobs_summary_sitesin_trinucmodel.csv",
    ]
    perchromosome, perregion, summary = (pd.read_csv(p) for p in paths)
    # the U_T is the one of ud mutability --sites sitesin_trinucmodel, not the whole-genome one
    own = pd.read_csv(mutability.table_paths(both_tables, SM)["ut_perchromosome"])
    assert sorted(perchromosome["UT"]) == sorted(own["UT"])
    assert not set(perchromosome["UT"]) & set(whole[0]["UT"])
    # the same constraint for both
    assert list(perchromosome["Constraint_used"]) == list(whole[0]["Constraint_used"])
    assert (perchromosome["Uobs"] == perchromosome["Constraint_used"] * perchromosome["UT"]).all()

    # the summary has no share of the counted positions (decision 20); the other columns are the same
    assert list(summary.columns) == uobs.summary_columns(SM)
    assert list(summary.columns) == [c for c in uobs.SUMMARY_COLUMNS if c not in uobs.SHARE_OF_COUNTED_COLUMNS]
    assert list(whole[2].columns) == uobs.SUMMARY_COLUMNS == uobs.summary_columns(WG)
    row = summary.iloc[0]
    assert np.isclose(row["Uobs"], perchromosome["Uobs"].sum())
    assert row["total_numb_sites"] == perregion["total_numb_sites"].sum() == own["numb_sites"].sum()
    # the constant was taken over these eight regions, so their mean rate is 1.34e-8
    assert np.isclose(row["mean_mutation_rate"], mutability.PERSITE_MU, rtol=1e-12, atol=0)
    assert np.isclose(row["UT"], 2 * mutability.PERSITE_MU * row["total_numb_sites"], rtol=1e-12, atol=0)
    assert not np.isclose(whole[2].iloc[0]["mean_mutation_rate"], mutability.PERSITE_MU, rtol=1e-12, atol=0)


def test_comparison_of_the_two_sets_of_sites(both_tables):
    with pytest.raises(FileNotFoundError, match="ud uobs --sites wholegenome"):
        uobs.run_comparison(both_tables)
    uobs.run(both_tables, WG, chromosomes=("1", "2"))
    with pytest.raises(FileNotFoundError, match="ud uobs --sites sitesin_trinucmodel"):
        uobs.run_comparison(both_tables)
    uobs.run(both_tables, SM, chromosomes=("1", "2"))
    path = uobs.run_comparison(both_tables)
    assert path == both_tables / "UT_methods_comparison_sitesin_trinucmodel.csv"
    table = pd.read_csv(path)
    assert list(table["Region"]) == [*regions.FIGURE_REGIONS, "total"]
    assert list(table.columns) == ["Region"] + [
        f"{quantity}_{suffix}" for quantity in ("numb_sites", "mutation_rate", "UT", "Uobs") for suffix in (WG, SM, "ratio")
    ]
    by_region = {name: pd.read_csv(uobs.table_paths(both_tables, name)["perregion"]).set_index("Region") for name in (WG, SM)}
    for name in (WG, SM):
        regions_only = table[table["Region"] != "total"].set_index("Region")
        assert (regions_only[f"numb_sites_{name}"] == by_region[name]["total_numb_sites"][regions_only.index]).all()
        assert np.allclose(regions_only[f"Uobs_{name}"], by_region[name]["Udregion"][regions_only.index])
        total = table[table["Region"] == "total"].iloc[0]
        assert total[f"numb_sites_{name}"] == by_region[name]["total_numb_sites"].sum()
        assert np.isclose(total[f"UT_{name}"], by_region[name]["UT"].sum())
        assert np.isclose(total[f"Uobs_{name}"], by_region[name]["Udregion"].sum())
        assert np.allclose(table[f"UT_{name}"], 2 * table[f"mutation_rate_{name}"] * table[f"numb_sites_{name}"])
    # every ratio is sites in the trinucleotide model over whole genome, and U_T = length x rate
    assert np.allclose(table["UT_ratio"], table[f"UT_{SM}"] / table[f"UT_{WG}"])
    assert np.allclose(table["UT_ratio"], table["numb_sites_ratio"] * table["mutation_rate_ratio"])
    with pytest.raises(ValueError, match="must hold exactly the regions"):
        uobs.comparison({WG: by_region[WG].reset_index(), SM: by_region[SM].reset_index().iloc[1:]})


def test_the_default_sites_of_the_commands_is_the_whole_genome(tmp_path):
    data_root = tmp_path / "data"
    for chrm in regions.AUTOSOMES:
        write_triplets(data_root, chrm)
        write_triplets(data_root, chrm, sites=SM)
    runner = CliRunner()
    written = {}
    for name, options in (("default", []), ("named", ["--sites", WG])):
        results = tmp_path / name
        write_constraint(results / "tables", chromosomes=regions.CHROMOSOMES_NO_Y)
        for command in ("mutability", "uobs"):
            arguments = [command, *options, "--results-dir", str(results)]
            if command == "mutability":
                arguments += ["--data-root", str(data_root)]
            result = runner.invoke(main, arguments)
            assert result.exit_code == 0, result.output
        written[name] = {p.name: p.read_bytes() for p in (results / "tables").iterdir()}
    assert written["default"] == written["named"]
    assert sum(name.endswith("_UTwholegenome.csv") for name in written["default"]) == 8
    assert not any("sitesin_trinucmodel" in name for name in written["default"])


def test_commands_for_the_sites_in_the_trinucleotide_model(tmp_path):
    data_root, results = tmp_path / "data", tmp_path / "results"
    for chrm in regions.AUTOSOMES:
        write_triplets(data_root, chrm)
        write_triplets(data_root, chrm, sites=SM)
    write_constraint(results / "tables", chromosomes=regions.CHROMOSOMES_NO_Y)
    runner = CliRunner()
    result = runner.invoke(main, ["compare-sites", "--results-dir", str(results)])
    assert result.exit_code != 0 and isinstance(result.exception, FileNotFoundError)
    for sites in (WG, SM):
        result = runner.invoke(main, ["mutability", "--sites", sites, "--data-root", str(data_root), "--results-dir", str(results)])
        assert result.exit_code == 0, result.output
        assert all(line.endswith(f"_{mutability.sites_of(sites).label}.csv") for line in result.output.splitlines())
        result = runner.invoke(main, ["uobs", "--sites", sites, "--results-dir", str(results)])
        assert result.exit_code == 0, result.output
        lines = result.output.splitlines()
        table = pd.read_csv(results / "tables" / f"Uobs_perregion_perchromosome_{mutability.sites_of(sites).label}.csv")
        assert float(lines[-1].split(": ")[1]) == table["Uobs"].sum() and len(table) == 8 * 22
    result = runner.invoke(main, ["compare-sites", "--results-dir", str(results)])
    assert result.exit_code == 0, result.output
    assert result.output.strip() == str(results / "tables" / "UT_methods_comparison_sitesin_trinucmodel.csv")
    result = runner.invoke(main, ["uobs", "--sites", "genome", "--results-dir", str(results)])
    assert result.exit_code == 2 and "Invalid value" in result.output
