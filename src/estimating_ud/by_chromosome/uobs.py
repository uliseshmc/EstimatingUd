"""U_obs: the constraint of every region and chromosome times its U_T, added up.

Reads tables only, all from the tables folder: the constraint of the trinucleotide model measured
against the stage 4 fit of intergenicAR under the gap flank of stage 3 (``ud constraint``, the
table ``trinuc_constraint_gapflank_<x>bpomitted.csv``; user's decision, 2026-12-17) and the tables
of ``ud mutability`` for one set of sites (``mutability.SITES``: U_T across the whole genome, or U_T
on the sites in the trinucleotide model). The quality-neutral constraint is not read any more. The
sites are an argument of every function that reads or names a table, and only the U_T tables with
the label of those sites are read: a U_obs is never computed from the U_T of the other sites.
Chromosomes 1-22; X is left out.

- U_obs of a region on a chromosome = constraint of that region on that chromosome x U_T of that
  region on that chromosome. A negative constraint is set to 0, so U_obs is 0 there
  (``constraint.used_constraint``, the rule the mean/SEM table of ``ud constraint`` follows too).
- The U_obs estimate is the sum over all regions and chromosomes.
- In the table per region, ``Constraint`` and ``Mut_rates`` are plain means over chromosomes;
  ``total_numb_sites``, ``UT`` and ``Udregion`` are sums over chromosomes, and the three
  ``*_fraction`` columns their share of the total over the regions. ``Udregion`` is therefore
  not ``Constraint`` x ``UT`` of that table.
- The regions are those the sites have a U_T for (``mutability.Sites.ut_regions``): the nine with a
  constraint, ``intergenic_RNA`` included, for both sets of sites. The constraint table must hold
  exactly those regions.
- The U_T on the sites in the trinucleotide model is that of one gap flank, and only the U_T of
  the flank of the constraint is read (:func:`ut_sites`): the tables
  ``*_sitesin_trinucmodel_gapflank_<x>bpomitted.csv`` of ``ud mutability --sites
  sitesin_trinucmodel --gap-flank <x>``. The U_T tables of those sites without a gap-flank label
  (2026-12-08, the filter without a flank, eight regions) are never read. So the constraint and
  the U_T are of the same filtered alignments.

``ud uobs --sites <sites> --gap-flank <x>`` writes three tables. Their names carry the label of the
sites (``_UTwholegenome`` or ``_sitesin_trinucmodel``) and then the gap flank of the constraint
(``_gapflank_<x>bpomitted``), since a U_obs depends on the filter through the constraint even where
its U_T does not:

    Uobs_perregion_perchromosome_<label>_gapflank_<x>bpomitted.csv   one row per region and chromosome
    Uobs_perregion_<label>_gapflank_<x>bpomitted.csv                 one row per region
    Uobs_summary_<label>_gapflank_<x>bpomitted.csv                   one row: the totals (:func:`summary_columns`)

The three tables without the gap-flank label (``Uobs_*_<label>.csv``) are of the quality-neutral
constraint and of the filter without a flank; nothing writes them any more.

``ud compare-sites`` puts the two sets of sites side by side, per region and in total
(:func:`comparison`): ``UT_methods_comparison_sitesin_trinucmodel_gapflank_<x>bpomitted.csv``.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from estimating_ud.regions import AUTOSOMES, CONSTRAINT_REGION_LABELS, check_flank, gapflank_label
from estimating_ud.by_chromosome import constraint as constraint_stage
from estimating_ud.by_chromosome import mutability as mutability_stage

SUBMODEL = "trinuc"
# the neutral reference of the constraint read here: the stage 4 fit of intergenicAR (ud constraint)
NEUTRAL = "main"
# Length of the haploid Human genome the regions with a U_T are compared with
HAPLOID_GENOME = 3.2 * 10**9
# The genic regions that are neither coding nor intergenic: their share of U_obs is reported
GENIC_NONCODING_REGIONS = ["intronsAR", "introns", "utr3", "utr5"]

PERCHROMOSOME_COLUMNS = ["Region", "Chromosome", "Constraint", "Constraint_used", "UT", "Uobs"]
SUMMARY_COLUMNS = [
    "Uobs",  # the estimate: sum of U_obs over all regions and chromosomes
    "total_numb_sites",  # length of the regions with a U_T
    "sites_constraint_estimate",  # every counted position: every region of ud human-triplets
    "fraction_of_sites_constraint_estimate",  # total_numb_sites / sites_constraint_estimate
    "fraction_of_haploid_genome",  # total_numb_sites / HAPLOID_GENOME
    "mean_mutation_rate",  # of the regions with a U_T, weighted by length
    "UT",  # U_T of those regions: sum over all regions and chromosomes
    "Udregion_fraction_genic_noncoding",  # share of U_obs in GENIC_NONCODING_REGIONS
]


# The two columns that say what share of the counted positions the regions with a U_T are. They
# exist only where regions without a constraint are counted too (across the whole genome:
# intergenicAR and other). On the sites in the trinucleotide model only the regions with a U_T are
# counted, the share would always be 1, and the columns are left out (decision 20 of
# docs/by_chromosome/human_seqtodo_plan.md).
SHARE_OF_COUNTED_COLUMNS = ["sites_constraint_estimate", "fraction_of_sites_constraint_estimate"]


def counts_other_regions(sites: str) -> bool:
    """True if the count tables of ``sites`` hold regions besides those that get a U_T."""
    return bool(set(mutability_stage.counted_regions(sites)) - set(mutability_stage.ut_regions(sites)))


def ut_sites(sites: str, flank: int) -> mutability_stage.Sites:
    """The sites whose U_T goes with a constraint of gap flank ``flank``.

    On the sites in the trinucleotide model that is the U_T counted on the alignments of the same
    flank, and no other; across the whole genome the U_T does not depend on the filter.
    """
    check_flank(flank)
    return mutability_stage.sites_of(sites, flank if mutability_stage.depends_on_filter(sites) else None)


def summary_columns(sites: str) -> list[str]:
    """The columns of the summary table of ``sites``."""
    if counts_other_regions(sites):
        return list(SUMMARY_COLUMNS)
    return [column for column in SUMMARY_COLUMNS if column not in SHARE_OF_COUNTED_COLUMNS]


def table_paths(tables_dir: Path, sites: str, flank: int | None) -> dict[str, Path]:
    """The three tables of ``ud uobs --sites <sites> --gap-flank <flank>``.

    ``flank`` has no default: it is the gap flank of the constraint the U_obs was computed with.
    ``None`` names the tables of before 2026-12-17 (quality-neutral constraint, filter without a
    flank), which nothing writes any more.
    """
    tables_dir = Path(tables_dir)
    label = mutability_stage.label_of(sites) + gapflank_label(flank)
    return {
        "perchromosome": tables_dir / f"Uobs_perregion_perchromosome_{label}.csv",
        "perregion": tables_dir / f"Uobs_perregion_{label}.csv",
        "summary": tables_dir / f"Uobs_summary_{label}.csv",
    }


def per_chromosome(
    constraint: pd.DataFrame, ut: pd.DataFrame, regions, chromosomes=tuple(AUTOSOMES)
) -> pd.DataFrame:
    """U_obs of every region and chromosome.

    ``constraint`` holds ``Region, Chromosome, Constraint`` and ``ut`` holds ``Region, Chromosome, UT``,
    both with ``Chromosome`` as text. Chromosomes of ``constraint`` outside ``chromosomes`` are dropped
    and a negative constraint is used as 0 (``constraint.used_constraint``).
    ``regions`` are the regions the sites have a U_T for (``mutability.Sites.ut_regions``). Both tables
    must hold exactly those regions, each on every chromosome: no row of either table is left out.
    """
    constraint = constraint_stage.used_constraint(constraint, chromosomes)
    table = constraint.merge(ut[["Region", "Chromosome", "UT"]], on=["Region", "Chromosome"], validate="one_to_one")
    expected = len(regions) * len(chromosomes)
    for name, held in (("constraint", constraint), ("U_T", ut)):
        if set(held["Region"]) != set(regions):
            missing = [region for region in regions if region not in set(held["Region"])]
            extra = sorted(set(held["Region"]) - set(regions))
            msg = (
                f"the {name} table must hold exactly the regions {', '.join(regions)}"
                + (f"; it lacks {', '.join(missing)}" if missing else "")
                + (f"; it also holds {', '.join(extra)}" if extra else "")
            )
            raise ValueError(msg)
    if not (len(table) == len(constraint) == len(ut) == expected):
        msg = (
            f"expected {expected} rows ({len(regions)} regions x {len(chromosomes)} chromosomes) in both tables; "
            f"the constraint table has {len(constraint)}, the U_T table {len(ut)}, and {len(table)} are in both"
        )
        raise ValueError(msg)
    table["Uobs"] = table["Constraint_used"] * table["UT"]
    return table[PERCHROMOSOME_COLUMNS]


def per_region(
    uobs_perchromosome: pd.DataFrame, numb_sites: pd.DataFrame, ut: pd.DataFrame, mut_rates: pd.DataFrame
) -> pd.DataFrame:
    """One row per region, in alphabetical order.

    ``numb_sites`` holds ``Region, total_numb_sites, fraction_of_total_sites``; ``ut`` holds
    ``Region, UT, UT_fraction``; ``mut_rates`` holds ``Region, Mut_rates`` (``ud mutability``).
    """
    # plain mean over chromosomes of the constraint with the negative values at 0
    constraint = uobs_perchromosome.groupby("Region", as_index=False)["Constraint_used"].mean()
    constraint.columns = ["Region", "Constraint"]
    # sum over chromosomes of the U_obs of the region on each chromosome
    udregion = uobs_perchromosome.groupby("Region", as_index=False)["Uobs"].sum().rename(columns={"Uobs": "Udregion"})

    table = (
        constraint.merge(numb_sites, on="Region").merge(ut, on="Region").merge(mut_rates, on="Region").merge(udregion, on="Region")
    )
    if len(table) != uobs_perchromosome["Region"].nunique():
        msg = "a region with a U_obs has no length, U_T or mutation-rate row"
        raise ValueError(msg)
    # the U_T of a region is the sum of the U_T that entered U_obs
    if not np.allclose(table.set_index("Region")["UT"], uobs_perchromosome.groupby("Region")["UT"].sum()):
        msg = "the U_T per region is not the sum of the U_T per region and chromosome: rerun ud mutability"
        raise ValueError(msg)

    table["Udregion_fraction"] = table["Udregion"] / table["Udregion"].sum()
    for column in ["fraction_of_total_sites", "UT_fraction", "Udregion_fraction"]:
        if not np.isclose(table[column].sum(), 1):
            msg = f"{column} adds up to {table[column].sum()!r} over the regions, not to 1"
            raise ValueError(msg)
    return table


def summary(
    uobs_perchromosome: pd.DataFrame,
    uobs_perregion: pd.DataFrame,
    ut_perchromosome: pd.DataFrame,
    sites_constraint_estimate: int | None,
) -> pd.DataFrame:
    """One row with the totals (:data:`SUMMARY_COLUMNS`).

    ``Uobs`` is the sum over regions and chromosomes. ``sites_constraint_estimate`` is the number of positions
    of every region of ``ud human-triplets``, the denominator of ``fraction_of_sites_constraint_estimate``;
    with None the two columns of :data:`SHARE_OF_COUNTED_COLUMNS` are left out of the table.
    """
    uobs = uobs_perchromosome["Uobs"].sum()
    if not np.isclose(uobs, uobs_perregion["Udregion"].sum()):
        msg = "the sum of U_obs per region and chromosome is not the sum of U_obs per region"
        raise ValueError(msg)
    total_numb_sites = sum(uobs_perregion["total_numb_sites"])
    genic_noncoding = uobs_perregion["Region"].isin(GENIC_NONCODING_REGIONS)
    columns = list(SUMMARY_COLUMNS)
    if sites_constraint_estimate is None:
        columns = [column for column in columns if column not in SHARE_OF_COUNTED_COLUMNS]
    row = {
        "Uobs": uobs,
        "total_numb_sites": total_numb_sites,
        "sites_constraint_estimate": sites_constraint_estimate,
        "fraction_of_sites_constraint_estimate": None if sites_constraint_estimate is None else total_numb_sites / sites_constraint_estimate,
        "fraction_of_haploid_genome": total_numb_sites / HAPLOID_GENOME,
        "mean_mutation_rate": sum(ut_perchromosome["mean_mutation_rate"] * ut_perchromosome["numb_sites"])
        / sum(ut_perchromosome["numb_sites"]),
        "UT": ut_perchromosome["UT"].sum(),
        "Udregion_fraction_genic_noncoding": uobs_perregion.loc[genic_noncoding, "Udregion_fraction"].sum(),
    }
    return pd.DataFrame([row], columns=columns)


def constraint_path(tables_dir: Path, flank: int) -> Path:
    """The constraint table read: trinucleotide model, stage 4 intergenicAR fit, gap flank ``flank``."""
    return constraint_stage.table_paths(tables_dir, SUBMODEL, NEUTRAL, flank=check_flank(flank))["constraint"]


def run(
    tables_dir: Path,
    sites: str,
    flank: int,
    chromosomes=tuple(AUTOSOMES),
) -> list[Path]:
    """Read the constraint and the ``ud mutability`` tables of ``sites`` in ``tables_dir``; write the three U_obs tables of ``sites`` there.

    ``flank`` is the gap flank of stage 3: it names the constraint table read (``ud constraint
    --gap-flank``) and the three tables written. Only the U_T tables with the label of ``sites`` are
    read. If one is missing nothing is written: the tables of the other sites are never used in
    their place.
    """
    tables_dir = Path(tables_dir)
    constraint_csv = constraint_path(tables_dir, flank)
    spec = ut_sites(sites, flank)
    inputs = mutability_stage.table_paths(tables_dir, sites, spec.flank)
    for path in (constraint_csv, *inputs.values()):
        if not path.is_file():
            mutability_command = f"ud mutability --sites {sites}" + ("" if spec.flank is None else f" --gap-flank {spec.flank}")
            msg = f"{path} is missing: run ud constraint --gap-flank {flank} and {mutability_command} first"
            raise FileNotFoundError(msg)

    constraint = pd.read_csv(constraint_csv, dtype={"Chromosome": str})
    ut_perchromosome = pd.read_csv(inputs["ut_perchromosome"], dtype={"Chromosome": str})
    # the first column of these two tables is a row number
    numb_sites = pd.read_csv(inputs["length_perregion"], index_col=0)
    ut = pd.read_csv(inputs["ut_perregion"], index_col=0)
    mut_rates = constraint_stage.load_mean_sem(inputs["mutrate_mean_sem"])["mean"].rename("Mut_rates").reset_index()
    sites_constraint_estimate = pd.read_csv(inputs["mutability"])["numb_sites"].sum() if counts_other_regions(sites) else None

    uobs_perchromosome = per_chromosome(constraint, ut_perchromosome, spec.ut_regions, chromosomes)
    uobs_perregion = per_region(uobs_perchromosome, numb_sites, ut, mut_rates)
    totals = summary(uobs_perchromosome, uobs_perregion, ut_perchromosome, sites_constraint_estimate)

    paths = table_paths(tables_dir, sites, flank)
    uobs_perchromosome.to_csv(paths["perchromosome"], index=False)
    uobs_perregion.to_csv(paths["perregion"], index=False)
    totals.to_csv(paths["summary"], index=False)
    return list(paths.values())


# ---------------------------------------------------------------- the two sets of sites side by side

COMPARED = ("wholegenome", "sitesin_trinucmodel")
COMPARISON_QUANTITIES = ["numb_sites", "mutation_rate", "UT", "Uobs"]
TOTAL_ROW = "total"


def comparison_path(tables_dir: Path, flank: int | None) -> Path:
    """The comparison table of the U_obs tables of ``flank`` (``None``: those of before 2026-12-17, see :func:`table_paths`)."""
    return Path(tables_dir) / f"UT_methods_comparison_{mutability_stage.label_of(COMPARED[1])}{gapflank_label(flank)}.csv"


def comparison(perregion: dict[str, pd.DataFrame], regions=tuple(CONSTRAINT_REGION_LABELS)) -> pd.DataFrame:
    """Length, mutation rate, U_T and U_obs of every region for both sets of sites, and their ratio.

    ``perregion`` holds the per-region table of ``ud uobs`` for each name of :data:`COMPARED`. One row
    per region in the order of ``regions``, then one row ``total``. ``mutation_rate`` is
    ``UT / (2 x numb_sites)``, the mean rate per site weighted by length (not the plain mean over
    chromosomes of the ``Mut_rates`` column), so that for every row
    ``UT ratio = numb_sites ratio x mutation_rate ratio``. Every ratio is sites in the trinucleotide
    model over whole genome; ``numb_sites_ratio`` is the share of the whole-genome length that the
    filtered positions are.

    Both tables must hold exactly ``regions``: by default the nine regions with a constraint, which
    both sets of sites have a U_T for.

    ``numb_sites_ratio`` is not the share of a subset everywhere. The intronsAR alignment holds the
    focal repeats inside exons, which across the whole genome are not intronsAR (``other`` or
    ``cds`` there): 0.9% to 3.3% of its bases on chromosomes 19, 21 and 22.
    """
    table = pd.DataFrame({"Region": [*regions, TOTAL_ROW]})
    for name in COMPARED:
        by_region = perregion[name].set_index("Region")
        if sorted(by_region.index) != sorted(regions):
            msg = f"the per-region U_obs table of {name} must hold exactly the regions {', '.join(regions)}"
            raise ValueError(msg)
        by_region = by_region.loc[list(regions)]
        columns = {"numb_sites": "total_numb_sites", "UT": "UT", "Uobs": "Udregion"}
        for quantity, column in columns.items():
            values = list(by_region[column])
            table[f"{quantity}_{name}"] = [*values, sum(values)]
        table[f"mutation_rate_{name}"] = table[f"UT_{name}"] / (2 * table[f"numb_sites_{name}"])
    whole, model = COMPARED
    ordered = ["Region"]
    for quantity in COMPARISON_QUANTITIES:
        table[f"{quantity}_ratio"] = table[f"{quantity}_{model}"] / table[f"{quantity}_{whole}"]
        ordered += [f"{quantity}_{whole}", f"{quantity}_{model}", f"{quantity}_ratio"]
    return table[ordered]


def run_comparison(tables_dir: Path, flank: int) -> Path:
    """Write the comparison table from the per-region tables of ``ud uobs --gap-flank <flank>`` for both sets of sites."""
    tables_dir = Path(tables_dir)
    check_flank(flank)
    perregion = {}
    for name in COMPARED:
        path = table_paths(tables_dir, name, flank)["perregion"]
        if not path.is_file():
            msg = f"{path} is missing: run ud uobs --sites {name} --gap-flank {flank} first"
            raise FileNotFoundError(msg)
        perregion[name] = pd.read_csv(path)
    regions = mutability_stage.ut_regions(COMPARED[0])
    if regions != mutability_stage.ut_regions(COMPARED[1]):
        msg = "the two sets of sites do not have a U_T for the same regions: there is nothing to put side by side"
        raise ValueError(msg)
    path = comparison_path(tables_dir, flank)
    comparison(perregion, regions).to_csv(path, index=False)
    return path
