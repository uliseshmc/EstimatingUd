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
from estimating_ud.by_chromosome import constraint, mutability, uobs

TRINUCLEOTIDES = list(triplet_counts.TRINUCLEOTIDES)
ALL_REGIONS = list(triplet_coords.REGIONS)
N_BLOCKS = 3
# the two sets of positions the trinucleotides are counted on
WG, SM = "wholegenome", "sitesin_trinucmodel"
SM_REGIONS = list(blocks_sitesin_trinucmodel.REGIONS)
# the gap flank of stage 3: it names the constraint table ud uobs reads and the tables it writes
FLANK = regions.GAP_FLANK
FLANK_LABEL = "_gapflank_6bpomitted"


def cli_tables(results):
    """Where the commands read and write the tables of a results folder given with ``--results-dir``."""
    return results / "tables" / "by_chromosome"


def flank_of(sites):
    """The gap flank the sites take: that of stage 3 on the sites in the trinucleotide model, none across the whole genome."""
    return FLANK if sites == SM else None


def write_triplets(data_root, chrm, seed=0, region_order=None, triplets_off_by=0, sites=WG):
    """A count table of ``sites`` for one chromosome with random counts; returns {region: counts}.

    Whole genome: ``human_triplets/chrm<chr>.csv``, the eleven regions of ``triplet_coords``. Sites in
    the trinucleotide model: ``human_triplets_sitesin_trinucmodel_gapflank_6bpomitted/chrm<chr>.csv``,
    nine regions with an ``n_fragments`` and an ``aln_length`` column, and the alnstat file of the
    alignment each row was counted on, which ``ud mutability`` compares the row with.
    """
    rng = random.Random(f"{seed}-{chrm}-{sites}")
    spec = mutability.sites_of(sites, flank_of(sites))
    path = spec.counts_csv(data_root, chrm)
    path.parent.mkdir(parents=True, exist_ok=True)
    model = sites == SM
    columns = ["n_fragments", "n_blocks", "length", "aln_length", "n_triplets"] if model else ["n_blocks", "length", "n_triplets"]
    lines = [",".join(["Region", "Chromosome", *columns, *TRINUCLEOTIDES])]
    counts = {}
    for region in region_order or spec.regions:
        counts[region] = [rng.randrange(1, 500) for _ in TRINUCLEOTIDES]
        n_triplets = sum(counts[region])
        # every block is two bases longer than the number of its trinucleotides
        length = n_triplets + 2 * N_BLOCKS
        row = [region, chrm, *([2] if model else []), N_BLOCKS, length, *([length] if model else []), n_triplets + triplets_off_by, *counts[region]]
        lines.append(",".join(str(x) for x in row))
        if model and region in regions.REGIONS:
            alnstat = regions.alnstat_path(data_root, region, chrm, "trinuc", FLANK)
            alnstat.parent.mkdir(parents=True, exist_ok=True)
            regions.write_alnstat(alnstat, length)
    path.write_text("\n".join(lines) + "\n")
    return counts


def write_constraint(tables_dir, chromosomes, negative=("intronsAR", "2"), skip=None, leave_out=(), also=()):
    """A constraint table, under the name ``ud uobs`` reads, for the regions that have a U_T.

    One value is negative and the (region, chromosome) ``skip`` is left out. ``leave_out`` are
    regions the table lacks and ``also`` regions it holds besides.
    """
    rows = []
    for chrm in chromosomes:
        for region in [*constraint_regions_with_ut(), *also]:
            if (region, chrm) == skip or region in leave_out:
                continue
            value = -0.02 if (region, chrm) == negative else random.Random(f"7-{region}-{chrm}").uniform(0.01, 0.7)
            rows.append({"Region": region, "Chromosome": chrm, "Constraint": value})
    path = uobs.constraint_path(tables_dir, FLANK)
    path.parent.mkdir(parents=True, exist_ok=True)
    table = pd.DataFrame(rows)
    table.to_csv(path, index=False)
    return table


def constraint_regions_with_ut(sites=WG):
    """The regions ``sites`` has a U_T for, in the order of ``regions.CONSTRAINT_REGIONS`` (a constraint table's order)."""
    with_ut = mutability.ut_regions(sites)
    return [region for region in regions.CONSTRAINT_REGIONS if region in with_ut]


def test_region_vocabularies():
    assert sorted(regions.CONSTRAINT_REGION_LABELS) == sorted(regions.CONSTRAINT_REGIONS)
    # every region with a constraint has a U_T, intergenic_RNA included, for both sets of sites
    for sites in (WG, SM):
        assert constraint_regions_with_ut(sites) == regions.CONSTRAINT_REGIONS and len(constraint_regions_with_ut(sites)) == 9
    assert set(regions.CONSTRAINT_REGIONS) < set(ALL_REGIONS)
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

    # the nine regions with a constraint get a U_T; intergenicAR and other enter the constant only
    with_ut = mutability.ut_regions(WG)
    nine = mutability.figure_regions(rates, with_ut)
    assert len(nine) == 18 and set(nine["Region"]) == set(regions.CONSTRAINT_REGIONS)
    assert "intergenic_RNA" in set(nine["Region"]) and not {"intergenicAR", "other"} & set(nine["Region"])
    with pytest.raises(ValueError, match="on every chromosome"):
        mutability.figure_regions(rates[~((rates["Region"] == "cds") & (rates["Chromosome"] == "2"))], with_ut)
    with pytest.raises(TypeError):
        mutability.figure_regions(rates)  # no default: the regions are those of the sites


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
    assert len(perchromosome) == 18 and set(perchromosome["Region"]) == set(regions.CONSTRAINT_REGIONS)
    ut = pd.read_csv(by["ut_perregion"], index_col=0)
    lengths = pd.read_csv(by["length_perregion"], index_col=0)
    assert list(ut["Region"]) == sorted(regions.CONSTRAINT_REGIONS) == list(lengths["Region"])
    assert "intergenic_RNA" in list(ut["Region"])
    # its U_T is the one of its row of the table of every region: 2 x rate x length
    every = mutability.mutation_rates(pd.read_csv(by["mutability"], dtype={"Chromosome": str}))
    rna = every[every["Region"] == "intergenic_RNA"]
    assert np.isclose(ut.set_index("Region").loc["intergenic_RNA", "UT"], (2 * rna["mean_mutation_rate"] * rna["numb_sites"]).sum())
    assert list(constraint.load_mean_sem(by["mutrate_mean_sem"]).index) == sorted(regions.CONSTRAINT_REGIONS)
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
    mutability.run(tmp_path / "data", cli_tables(tmp_path), WG, chromosomes=("1", "2"))
    return cli_tables(tmp_path)


def test_uobs_tables(tables):
    constraint_table = write_constraint(tables, chromosomes=("1", "2", "X"))  # X is in the constraint table only
    paths = uobs.run(tables, WG, FLANK, chromosomes=("1", "2"))
    assert [p.name for p in paths] == [
        "Uobs_perregion_perchromosome_UTwholegenome_gapflank_6bpomitted.csv",
        "Uobs_perregion_UTwholegenome_gapflank_6bpomitted.csv",
        "Uobs_summary_UTwholegenome_gapflank_6bpomitted.csv",
    ]
    perchromosome = pd.read_csv(paths[0], dtype={"Chromosome": str})
    perregion = pd.read_csv(paths[1])
    summary = pd.read_csv(paths[2])

    assert list(perchromosome.columns) == uobs.PERCHROMOSOME_COLUMNS
    assert len(perchromosome) == 18 and set(perchromosome["Chromosome"]) == {"1", "2"}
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
    assert list(perregion["Region"]) == sorted(regions.CONSTRAINT_REGIONS)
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
    with pytest.raises(ValueError, match="9 regions x 2 chromosomes"):
        uobs.run(tables, WG, FLANK, chromosomes=("1", "2"))
    # the U_T tables hold chromosomes 1 and 2 only
    write_constraint(tables, chromosomes=("1", "2", "3"))
    with pytest.raises(ValueError, match="9 regions x 3 chromosomes"):
        uobs.run(tables, WG, FLANK, chromosomes=("1", "2", "3"))


def test_uobs_needs_the_constraint_of_exactly_the_regions_with_a_u_t(both_tables):
    before = sorted(p.name for p in both_tables.iterdir())
    for sites in (WG, SM):
        # a constraint table of eight regions (the quality-neutral one, of before intergenic_RNA) gives no
        # U_obs: the U_T of intergenic_RNA would have no constraint
        write_constraint(both_tables, chromosomes=("1", "2"), leave_out=("intergenic_RNA",))
        with pytest.raises(ValueError, match="the constraint table must hold exactly the regions .*; it lacks intergenic_RNA"):
            uobs.run(both_tables, sites, FLANK, chromosomes=("1", "2"))
        # nor does a table that holds a region without a U_T: no row is left out to make the two fit
        write_constraint(both_tables, chromosomes=("1", "2"), also=("intergenicAR",))
        with pytest.raises(ValueError, match="the constraint table must hold exactly the regions .*; it also holds intergenicAR"):
            uobs.run(both_tables, sites, FLANK, chromosomes=("1", "2"))
    uobs.constraint_path(both_tables, FLANK).unlink()
    assert sorted(p.name for p in both_tables.iterdir()) == before  # nothing was written


def test_uobs_names_the_missing_table(tables):
    with pytest.raises(FileNotFoundError, match="trinuc_constraint_gapflank_6bpomitted.csv is missing: run ud constraint --gap-flank 6"):
        uobs.run(tables, WG, FLANK, chromosomes=("1", "2"))
    write_constraint(tables, chromosomes=("1", "2"))
    with pytest.raises(FileNotFoundError, match="trinuc_constraint_gapflank_10bpomitted.csv is missing"):
        uobs.run(tables, WG, 10, chromosomes=("1", "2"))  # no constraint table for that flank
    for flank in (None, -1, "6"):
        with pytest.raises(ValueError, match="gap flank"):
            uobs.run(tables, WG, flank, chromosomes=("1", "2"))


def test_uobs_reads_the_gap_flank_constraint_and_never_the_quality_neutral_one(tables):
    # the table of ud constraint (stage 4 intergenicAR fit, gap flank) is the one read
    assert uobs.constraint_path(tables, 6) == constraint.table_paths(tables, "trinuc", "main", flank=6)["constraint"]
    assert uobs.constraint_path(tables, 6).name == "trinuc_constraint_gapflank_6bpomitted.csv"
    assert (uobs.SUBMODEL, uobs.NEUTRAL) == ("trinuc", "main")
    # a quality-neutral table, and a table of the filter without a flank, are not read in its place
    table = write_constraint(tables, chromosomes=("1", "2"))
    uobs.constraint_path(tables, FLANK).unlink()
    for path in (constraint.table_paths(tables, "trinuc", "quality")["constraint"], constraint.table_paths(tables, "trinuc")["constraint"]):
        table.to_csv(path, index=False)
    with pytest.raises(FileNotFoundError, match="trinuc_constraint_gapflank_6bpomitted.csv is missing"):
        uobs.run(tables, WG, FLANK, chromosomes=("1", "2"))
    assert not list(tables.glob("Uobs_*"))
    # the tables written carry the flank of the constraint they were computed with
    table.to_csv(uobs.constraint_path(tables, 10), index=False)
    assert [p.name for p in uobs.run(tables, WG, 10, chromosomes=("1", "2"))] == [
        "Uobs_perregion_perchromosome_UTwholegenome_gapflank_10bpomitted.csv",
        "Uobs_perregion_UTwholegenome_gapflank_10bpomitted.csv",
        "Uobs_summary_UTwholegenome_gapflank_10bpomitted.csv",
    ]


def test_mutability_and_uobs_commands(tmp_path):
    data_root, results = tmp_path / "data", tmp_path / "results"
    for chrm in regions.AUTOSOMES:
        write_triplets(data_root, chrm)
    runner = CliRunner()
    result = runner.invoke(main, ["mutability", "--data-root", str(data_root), "--results-dir", str(results)])
    assert result.exit_code == 0, result.output
    assert len(result.output.splitlines()) == 5

    write_constraint(cli_tables(results), chromosomes=regions.CHROMOSOMES_NO_Y)
    result = runner.invoke(main, ["uobs", "--results-dir", str(results)])
    assert result.exit_code == 0, result.output
    lines = result.output.splitlines()
    assert len(lines) == 4 and lines[-1].startswith("U_obs: ")
    perchromosome = pd.read_csv(cli_tables(results) / f"Uobs_perregion_perchromosome_UTwholegenome{FLANK_LABEL}.csv", dtype={"Chromosome": str})
    assert len(perchromosome) == 9 * 22 and "X" not in set(perchromosome["Chromosome"])
    assert float(lines[-1].split(": ")[1]) == perchromosome["Uobs"].sum()


# ---- the two sets of sites: U_T across the whole genome and U_T on the sites in the trinucleotide model


def test_sites_vocabulary():
    assert list(mutability.SITES) == [WG, SM] == list(cli.SITES_CHOICES) == list(uobs.COMPARED)
    whole, model = mutability.sites_of(WG), mutability.sites_of(SM, FLANK)
    assert (whole.label, model.label) == ("UTwholegenome", "sitesin_trinucmodel") == (mutability.label_of(WG), mutability.label_of(SM))
    assert list(whole.regions) == ALL_REGIONS == list(mutability.counted_regions(WG)) and len(whole.regions) == 11
    assert list(model.regions) == SM_REGIONS == list(mutability.counted_regions(SM)) and len(model.regions) == 9
    # the regions that get a U_T, in the order of the figures: every region with a constraint, for both
    assert list(whole.ut_regions) == list(model.ut_regions) == list(regions.CONSTRAINT_REGION_LABELS)
    assert sorted(model.ut_regions) == sorted(model.regions)  # it counts nothing else
    assert set(whole.regions) - set(whole.ut_regions) == {"intergenicAR", "other"}
    for sites in (WG, SM):
        assert mutability.region_labels(sites) == regions.CONSTRAINT_REGION_LABELS
        assert list(mutability.region_labels(sites)) == list(mutability.ut_regions(sites))
    assert uobs.counts_other_regions(WG) and not uobs.counts_other_regions(SM)
    # there is no default: a table is never read or named without saying which sites are meant
    with pytest.raises(TypeError):
        mutability.table_paths("tables")
    with pytest.raises(ValueError, match="sites must be one of wholegenome, sitesin_trinucmodel"):
        mutability.table_paths("tables", "UTwholegenome")
    with pytest.raises(ValueError, match="sites must be one of wholegenome, sitesin_trinucmodel"):
        uobs.table_paths("tables", "UTwholegenome", FLANK)
    # nor without saying which gap flank its constraint is of
    for arguments in (("tables",), ("tables", WG)):
        with pytest.raises(TypeError):
            uobs.table_paths(*arguments)
        with pytest.raises(TypeError):
            uobs.run(*arguments)
    with pytest.raises(TypeError):
        mutability.run("data", "tables")
    with pytest.raises(TypeError):
        uobs.run_comparison("tables")
    assert not hasattr(mutability, "LABEL")


def test_the_sites_in_the_trinucleotide_model_are_those_of_one_gap_flank():
    whole, model = mutability.sites_of(WG), mutability.sites_of(SM, FLANK)
    assert mutability.depends_on_filter(SM) and not mutability.depends_on_filter(WG)
    assert (whole.flank, model.flank) == (None, 6)
    assert (whole.table_label, model.table_label) == ("UTwholegenome", "sitesin_trinucmodel_gapflank_6bpomitted")
    assert whole.counts_csv("d", "3").parts[-2:] == ("human_triplets", "chrm3.csv")
    assert model.counts_csv("d", "3").parts[-2:] == ("human_triplets_sitesin_trinucmodel_gapflank_6bpomitted", "chrm3.csv")
    assert model.counts_command == "ud triplets-sitesin-trinucmodel --gap-flank 6"
    other = mutability.sites_of(SM, 10)
    assert other.table_label == "sitesin_trinucmodel_gapflank_10bpomitted" and other.counts_csv("d", "3") != model.counts_csv("d", "3")
    # without a flank those sites name nothing: the unlabelled tables of 2026-12-08 are never read or written
    for call in (mutability.sites_of, lambda sites: mutability.table_paths("tables", sites), lambda sites: mutability.run("data", "tables", sites)):
        with pytest.raises(ValueError, match="sitesin_trinucmodel are the positions of the alignments of one gap flank"):
            call(SM)
    for flank in (-1, "6", True):
        with pytest.raises(ValueError, match="gap flank"):
            mutability.sites_of(SM, flank)
    # the whole genome takes none: its positions do not depend on the filter
    with pytest.raises(ValueError, match="wholegenome do not depend on the filter"):
        mutability.sites_of(WG, FLANK)
    with pytest.raises(ValueError, match="wholegenome do not depend on the filter"):
        mutability.table_paths("tables", WG, FLANK)
    # ud uobs gives each set of sites the flank it takes: that of the constraint, or none
    assert uobs.ut_sites(WG, FLANK) == whole and uobs.ut_sites(SM, FLANK).flank == FLANK == 6
    assert uobs.ut_sites(SM, 10).table_label == "sitesin_trinucmodel_gapflank_10bpomitted"
    for sites in (WG, SM):
        with pytest.raises(ValueError, match="gap flank"):
            uobs.ut_sites(sites, None)


def test_no_table_of_one_set_of_sites_has_the_name_of_a_table_of_the_other(tmp_path):
    names = {}
    for sites in (WG, SM):
        paths = [
            *mutability.table_paths(tmp_path, sites, flank_of(sites)).values(),
            *uobs.table_paths(tmp_path, sites, FLANK).values(),
            *uobs.table_paths(tmp_path, sites, None).values(),  # the tables of before the gap flank
        ]
        names[sites] = {p.name for p in paths}
        assert len(names[sites]) == 11
    assert not names[WG] & names[SM]
    assert all(name.endswith(("_UTwholegenome.csv", f"_UTwholegenome{FLANK_LABEL}.csv")) for name in names[WG])
    assert all(name.endswith(("_sitesin_trinucmodel.csv", f"_sitesin_trinucmodel{FLANK_LABEL}.csv")) for name in names[SM])
    # a U_obs table says which gap flank its constraint is of; a U_T table of the whole genome has none
    assert [p.name for p in uobs.table_paths(tmp_path, WG, FLANK).values()] == [
        f"Uobs_perregion_perchromosome_UTwholegenome{FLANK_LABEL}.csv",
        f"Uobs_perregion_UTwholegenome{FLANK_LABEL}.csv",
        f"Uobs_summary_UTwholegenome{FLANK_LABEL}.csv",
    ]
    assert uobs.table_paths(tmp_path, WG, None)["summary"].name == "Uobs_summary_UTwholegenome.csv"
    # on the sites in the trinucleotide model the U_T tables carry the flank too, and the U_obs tables carry it once
    assert all(p.name.endswith(f"_sitesin_trinucmodel{FLANK_LABEL}.csv") for p in mutability.table_paths(tmp_path, SM, FLANK).values())
    assert [p.name for p in uobs.table_paths(tmp_path, SM, FLANK).values()] == [
        f"Uobs_perregion_perchromosome_sitesin_trinucmodel{FLANK_LABEL}.csv",
        f"Uobs_perregion_sitesin_trinucmodel{FLANK_LABEL}.csv",
        f"Uobs_summary_sitesin_trinucmodel{FLANK_LABEL}.csv",
    ]
    assert uobs.comparison_path(tmp_path, FLANK).name == f"UT_methods_comparison_sitesin_trinucmodel{FLANK_LABEL}.csv"
    assert uobs.comparison_path(tmp_path, None).name == "UT_methods_comparison_sitesin_trinucmodel.csv"


def test_mutability_of_the_sites_in_the_trinucleotide_model(tmp_path):
    data_root, tables = tmp_path / "data", tmp_path / "tables"
    counts = {chrm: write_triplets(data_root, chrm, sites=SM) for chrm in ("1", "2")}
    table = mutability.mutability_table(data_root, SM, FLANK, chromosomes=("1", "2"))
    assert list(table["Region"]) == SM_REGIONS * 2  # nine regions: no intergenicAR, no other
    model = oman_model.relative_mutability()
    weights = np.array([model[k] for k in TRINUCLEOTIDES])
    for row in table.itertuples():
        n = np.array(counts[row.Chromosome][row.Region])
        assert row.numb_sites == n.sum() + 2 * N_BLOCKS
        assert np.isclose(row.mean_mutability, (n * weights).sum() / n.sum(), rtol=1e-13)

    # the constant is taken over the nine regions themselves: their mean rate is 1.34e-8
    rates = mutability.mutation_rates(table)
    weighted = (rates["mean_mutation_rate"] * rates["numb_sites"]).sum() / rates["numb_sites"].sum()
    assert np.isclose(weighted, mutability.PERSITE_MU, rtol=1e-12, atol=0)
    assert len(mutability.figure_regions(rates, mutability.ut_regions(SM))) == 18

    paths = mutability.run(data_root, tables, SM, FLANK, chromosomes=("1", "2"))
    assert [p.name for p in paths] == [
        "mutability_motiflength3_sitesin_trinucmodel_gapflank_6bpomitted.csv",
        "average_mutrates_motiflength3_mean_sem_sitesin_trinucmodel_gapflank_6bpomitted.csv",
        "UT_perregion_perchromosome_motiflength3_sitesin_trinucmodel_gapflank_6bpomitted.csv",
        "UT_perregion_motiflength3_sitesin_trinucmodel_gapflank_6bpomitted.csv",
        "length_perregion_sitesin_trinucmodel_gapflank_6bpomitted.csv",
    ]
    assert sorted(p.name for p in tables.iterdir()) == sorted(p.name for p in paths)  # nothing else is written
    perchromosome = pd.read_csv(paths[2], dtype={"Chromosome": str})
    assert len(perchromosome) == 18 and set(perchromosome["Region"]) == set(regions.CONSTRAINT_REGIONS)  # intergenic_RNA too
    assert np.isclose(perchromosome["UT"].sum(), 2 * mutability.PERSITE_MU * perchromosome["numb_sites"].sum(), rtol=1e-12, atol=0)


def test_mutability_reads_the_count_tables_of_its_own_sites_only(tmp_path):
    data_root = tmp_path / "data"
    write_triplets(data_root, "1")  # whole genome only
    missing = "human_triplets_sitesin_trinucmodel_gapflank_6bpomitted/chrm1.csv is missing: run ud triplets-sitesin-trinucmodel --gap-flank 6 --chrm 1"
    with pytest.raises(FileNotFoundError, match=missing):
        mutability.run(data_root, tmp_path / "tables", SM, FLANK, chromosomes=("1",))
    assert not (tmp_path / "tables").exists()
    # the count tables of 2026-12-08, in the folder without a gap-flank label, are not read in their place
    old = regions.human_triplets_sitesin_trinucmodel_csv(data_root, "1", None)
    old.parent.mkdir(parents=True)
    old.write_text(mutability.sites_of(WG).counts_csv(data_root, "1").read_text())
    with pytest.raises(FileNotFoundError, match=missing):
        mutability.run(data_root, tmp_path / "tables", SM, FLANK, chromosomes=("1",))
    # nor those of another flank
    write_triplets(data_root, "1", sites=SM)
    with pytest.raises(FileNotFoundError, match="human_triplets_sitesin_trinucmodel_gapflank_10bpomitted/chrm1.csv is missing"):
        mutability.run(data_root, tmp_path / "tables", SM, 10, chromosomes=("1",))
    # a table of the other sites under the name of these is refused: it holds other regions
    write_triplets(data_root, "1", sites=SM, region_order=ALL_REGIONS)
    with pytest.raises(ValueError, match="one row per region"):
        mutability.mutability_table(data_root, SM, FLANK, chromosomes=("1",))
    assert not (tmp_path / "tables").exists()


def test_mutability_refuses_counts_of_an_alignment_that_was_written_again(tmp_path):
    # the count tables of the sites in the trinucleotide model say how many columns the alignment of
    # each row held; ud mutability compares that with the alnstat file in the store, so that the U_T
    # is of the positions the fits, and the constraint, are of
    data_root, tables = tmp_path / "data", tmp_path / "tables"
    for chrm in ("1", "2"):
        write_triplets(data_root, chrm, sites=SM)
    mutability.mutability_table(data_root, SM, FLANK, chromosomes=("1", "2"))
    for region, name in (("introns", "trinucleotide_filtered_alnstat_gapflank_6bpomitted.txt"), ("cds", "trinucleotide_filtered_alnstat.txt")):
        path = regions.alnstat_path(data_root, region, "2", "trinuc", FLANK)
        assert path.name == name  # cds: the alignment of stage 1, which has no flank
        length = regions.read_alnstat(path)
        regions.write_alnstat(path, length - 3)  # the stage filtered again and kept other columns
        with pytest.raises(ValueError, match=rf"chrm2.csv, {region}: counted on an alignment of {length} columns, but .* says {length - 3}"):
            mutability.run(data_root, tables, SM, FLANK, chromosomes=("1", "2"))
        assert not tables.exists()  # nothing is written
        mutability.mutability_table(data_root, SM, FLANK, chromosomes=("1",))  # chromosome 1 is untouched
        path.unlink()
        with pytest.raises(FileNotFoundError, match=f"{name} is missing"):
            mutability.run(data_root, tables, SM, FLANK, chromosomes=("1", "2"))
        regions.write_alnstat(path, length)
    assert len(mutability.run(data_root, tables, SM, FLANK, chromosomes=("1", "2"))) == 5
    # the whole-genome counts are of the annotation, not of an alignment: nothing is compared
    write_triplets(data_root, "1")
    assert len(mutability.mutability_table(data_root, WG, chromosomes=("1",))) == len(ALL_REGIONS)


@pytest.fixture
def both_tables(tmp_path):
    """A tables folder with the ``ud mutability`` tables of both sets of sites; no constraint table (:func:`run_uobs`)."""
    for chrm in ("1", "2"):
        write_triplets(tmp_path / "data", chrm)
        write_triplets(tmp_path / "data", chrm, sites=SM)
    for sites in (WG, SM):
        mutability.run(tmp_path / "data", tmp_path / "tables", sites, flank_of(sites), chromosomes=("1", "2"))
    return tmp_path / "tables"


def run_uobs(tables_dir, sites, chromosomes=("1", "2")):
    """Write the constraint table (X in it too), then the three U_obs tables of ``sites``."""
    write_constraint(tables_dir, chromosomes=(*chromosomes, "X"))
    return uobs.run(tables_dir, sites, FLANK, chromosomes=chromosomes)


def test_uobs_never_uses_the_u_t_of_the_other_sites(tables):
    # ``tables`` holds the whole-genome tables only, and a constraint table
    write_constraint(tables, chromosomes=("1", "2"))
    # and U_T tables of the sites in the trinucleotide model without a gap-flank label, as those of 2026-12-08
    for key, path in mutability.table_paths(tables, WG).items():
        (tables / path.name.replace("UTwholegenome", "sitesin_trinucmodel")).write_text(path.read_text())
    before = sorted(p.name for p in tables.iterdir())
    missing = r"_sitesin_trinucmodel_gapflank_6bpomitted.csv is missing: run .* ud mutability --sites sitesin_trinucmodel --gap-flank 6"
    with pytest.raises(FileNotFoundError, match=missing):
        uobs.run(tables, SM, FLANK, chromosomes=("1", "2"))
    assert sorted(p.name for p in tables.iterdir()) == before  # nothing was written
    result = CliRunner().invoke(main, ["uobs", "--sites", SM, "--results-dir", str(tables.parent.parent)])
    assert result.exit_code != 0 and isinstance(result.exception, FileNotFoundError)
    assert not list(tables.glob("Uobs_*_sitesin_trinucmodel*.csv"))


def test_uobs_reads_the_u_t_of_the_flank_of_its_constraint(both_tables):
    # the U_T of the sites in the trinucleotide model is of the alignments of flank 6; a constraint of
    # another flank finds no U_T, though across the whole genome the same U_T goes with any constraint
    table = write_constraint(both_tables, chromosomes=("1", "2"))
    table.to_csv(uobs.constraint_path(both_tables, 10), index=False)
    assert len(uobs.run(both_tables, WG, 10, chromosomes=("1", "2"))) == 3
    with pytest.raises(FileNotFoundError, match=r"_sitesin_trinucmodel_gapflank_10bpomitted.csv is missing: run ud constraint --gap-flank 10 and ud mutability --sites sitesin_trinucmodel --gap-flank 10"):
        uobs.run(both_tables, SM, 10, chromosomes=("1", "2"))
    assert not list(both_tables.glob("Uobs_*_sitesin_trinucmodel_gapflank_10bpomitted.csv"))


def test_uobs_of_the_sites_in_the_trinucleotide_model(both_tables):
    whole = [pd.read_csv(p) for p in run_uobs(both_tables, WG)]
    paths = run_uobs(both_tables, SM)
    assert [p.name for p in paths] == [
        f"Uobs_perregion_perchromosome_sitesin_trinucmodel{FLANK_LABEL}.csv",
        f"Uobs_perregion_sitesin_trinucmodel{FLANK_LABEL}.csv",
        f"Uobs_summary_sitesin_trinucmodel{FLANK_LABEL}.csv",
    ]
    perchromosome, perregion, summary = (pd.read_csv(p) for p in paths)
    # the U_T is the one of ud mutability --sites sitesin_trinucmodel --gap-flank 6, not the whole-genome one
    own = pd.read_csv(mutability.table_paths(both_tables, SM, FLANK)["ut_perchromosome"])
    assert sorted(perchromosome["UT"]) == sorted(own["UT"])
    assert not set(perchromosome["UT"]) & set(whole[0]["UT"])
    # the same constraint for both, in the same nine regions
    assert set(perchromosome["Region"]) == set(regions.CONSTRAINT_REGIONS) and len(perchromosome) == 18 == len(whole[0])
    assert list(perchromosome["Region"]) == list(whole[0]["Region"])
    assert list(perchromosome["Constraint_used"]) == list(whole[0]["Constraint_used"])
    assert (perchromosome["Uobs"] == perchromosome["Constraint_used"] * perchromosome["UT"]).all()

    # the summary has no share of the counted positions (decision 20); the other columns are the same
    assert list(summary.columns) == uobs.summary_columns(SM)
    assert list(summary.columns) == [c for c in uobs.SUMMARY_COLUMNS if c not in uobs.SHARE_OF_COUNTED_COLUMNS]
    assert list(whole[2].columns) == uobs.SUMMARY_COLUMNS == uobs.summary_columns(WG)
    row = summary.iloc[0]
    assert np.isclose(row["Uobs"], perchromosome["Uobs"].sum())
    assert row["total_numb_sites"] == perregion["total_numb_sites"].sum() == own["numb_sites"].sum()
    # the constant was taken over these nine regions, so their mean rate is 1.34e-8
    assert np.isclose(row["mean_mutation_rate"], mutability.PERSITE_MU, rtol=1e-12, atol=0)
    assert np.isclose(row["UT"], 2 * mutability.PERSITE_MU * row["total_numb_sites"], rtol=1e-12, atol=0)
    assert not np.isclose(whole[2].iloc[0]["mean_mutation_rate"], mutability.PERSITE_MU, rtol=1e-12, atol=0)


def test_comparison_of_the_two_sets_of_sites(both_tables):
    with pytest.raises(FileNotFoundError, match="ud uobs --sites wholegenome"):
        uobs.run_comparison(both_tables, FLANK)
    run_uobs(both_tables, WG)
    with pytest.raises(FileNotFoundError, match="ud uobs --sites sitesin_trinucmodel"):
        uobs.run_comparison(both_tables, FLANK)
    run_uobs(both_tables, SM)
    path = uobs.run_comparison(both_tables, FLANK)
    assert path == uobs.comparison_path(both_tables, FLANK) and path.name == f"UT_methods_comparison_sitesin_trinucmodel{FLANK_LABEL}.csv"

    by_region = {name: pd.read_csv(uobs.table_paths(both_tables, name, FLANK)["perregion"]).set_index("Region") for name in (WG, SM)}
    table = pd.read_csv(path)
    # the nine regions with a constraint, in the order of the figures, and their total
    assert list(table["Region"]) == [*regions.CONSTRAINT_REGION_LABELS, "total"] and "intergenic_RNA" in list(table["Region"])
    assert list(table.columns) == ["Region"] + [
        f"{quantity}_{suffix}" for quantity in ("numb_sites", "mutation_rate", "UT", "Uobs") for suffix in (WG, SM, "ratio")
    ]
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
    # two tables that do not hold the same regions are not put side by side
    with pytest.raises(ValueError, match="must hold exactly the regions"):
        uobs.comparison({WG: by_region[WG].reset_index(), SM: by_region[SM].reset_index().iloc[1:]})
    with pytest.raises(ValueError, match="per-region U_obs table of wholegenome must hold exactly the regions"):
        uobs.comparison({WG: by_region[WG].drop(index="intergenic_RNA").reset_index(), SM: by_region[SM].reset_index()})


def test_the_default_sites_of_the_commands_is_the_whole_genome(tmp_path):
    data_root = tmp_path / "data"
    for chrm in regions.AUTOSOMES:
        write_triplets(data_root, chrm)
        write_triplets(data_root, chrm, sites=SM)
    runner = CliRunner()
    written = {}
    for name, options in (("default", []), ("named", ["--sites", WG])):
        results = tmp_path / name
        write_constraint(cli_tables(results), chromosomes=regions.CHROMOSOMES_NO_Y)
        for command in ("mutability", "uobs"):
            arguments = [command, *options, "--results-dir", str(results)]
            if command == "mutability":
                arguments += ["--data-root", str(data_root)]
            result = runner.invoke(main, arguments)
            assert result.exit_code == 0, result.output
        written[name] = {p.name: p.read_bytes() for p in (cli_tables(results)).iterdir()}
    assert written["default"] == written["named"]
    assert sum(name.endswith("_UTwholegenome.csv") for name in written["default"]) == 5
    assert sum(name.endswith(f"_UTwholegenome{FLANK_LABEL}.csv") for name in written["default"]) == 3
    assert not any("sitesin_trinucmodel" in name for name in written["default"])


def test_commands_for_the_sites_in_the_trinucleotide_model(tmp_path):
    data_root, results = tmp_path / "data", tmp_path / "results"
    for chrm in regions.AUTOSOMES:
        write_triplets(data_root, chrm)
        write_triplets(data_root, chrm, sites=SM)
    runner = CliRunner()
    result = runner.invoke(main, ["compare-sites", "--results-dir", str(results)])
    assert result.exit_code != 0 and isinstance(result.exception, FileNotFoundError)
    write_constraint(cli_tables(results), chromosomes=regions.CHROMOSOMES_NO_Y)
    for sites in (WG, SM):
        result = runner.invoke(main, ["mutability", "--sites", sites, "--data-root", str(data_root), "--results-dir", str(results)])
        assert result.exit_code == 0, result.output
        # the default flank of the sites in the trinucleotide model is that of stage 3
        ending = f"_{mutability.sites_of(sites, flank_of(sites)).table_label}.csv"
        assert len(result.output.splitlines()) == 5 and all(line.endswith(ending) for line in result.output.splitlines())
        result = runner.invoke(main, ["uobs", "--sites", sites, "--results-dir", str(results)])
        assert result.exit_code == 0, result.output
        lines = result.output.splitlines()
        table = pd.read_csv(cli_tables(results) / f"Uobs_perregion_perchromosome_{mutability.label_of(sites)}{FLANK_LABEL}.csv")
        assert float(lines[-1].split(": ")[1]) == table["Uobs"].sum() and len(table) == 9 * 22
    assert ending == "_sitesin_trinucmodel_gapflank_6bpomitted.csv"
    # both sets of sites hold the nine regions: the comparison is written
    result = runner.invoke(main, ["compare-sites", "--results-dir", str(results)])
    assert result.exit_code == 0, result.output
    assert result.output.strip() == str(cli_tables(results) / f"UT_methods_comparison_sitesin_trinucmodel{FLANK_LABEL}.csv")
    assert len(pd.read_csv(result.output.strip())) == 10
    # the whole genome takes no flank
    result = runner.invoke(main, ["mutability", "--gap-flank", "6", "--data-root", str(data_root), "--results-dir", str(results)])
    assert result.exit_code == 2 and "--gap-flank is for --sites sitesin_trinucmodel" in result.output
    # the flank is an option of ud uobs: it names the constraint read, and no table is found for another
    result = runner.invoke(main, ["uobs", "--gap-flank", "10", "--results-dir", str(results)])
    assert result.exit_code != 0 and isinstance(result.exception, FileNotFoundError)
    assert "trinuc_constraint_gapflank_10bpomitted.csv is missing" in str(result.exception)
    result = runner.invoke(main, ["uobs", "--sites", "genome", "--results-dir", str(results)])
    assert result.exit_code == 2 and "Invalid value" in result.output
