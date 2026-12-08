"""U_obs: the constraint of every region and chromosome times its U_T, added up.

Reads tables only, all from the tables folder: the constraint of the trinucleotide model measured
against the quality-aligned intergenicAR (``ud constraint --neutral quality``) and the tables of
``ud mutability`` (U_T across the whole genome). Chromosomes 1-22; X is left out.

- U_obs of a region on a chromosome = constraint of that region on that chromosome x U_T of that
  region on that chromosome. A negative constraint is set to 0, so U_obs is 0 there
  (``constraint.used_constraint``, the rule the mean/SEM table of ``ud constraint`` follows too).
- The U_obs estimate is the sum over all regions and chromosomes.
- In the table per region, ``Constraint`` and ``Mut_rates`` are plain means over chromosomes;
  ``total_numb_sites``, ``UT`` and ``Udregion`` are sums over chromosomes, and the three
  ``*_fraction`` columns their share of the total over the eight regions. ``Udregion`` is therefore
  not ``Constraint`` x ``UT`` of that table.

``ud uobs`` writes three tables, labelled ``_UTwholegenome``:

    Uobs_perregion_perchromosome_UTwholegenome.csv   one row per region and chromosome
    Uobs_perregion_UTwholegenome.csv                 one row per region
    Uobs_summary_UTwholegenome.csv                   one row: the totals (columns in ``SUMMARY_COLUMNS``)
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from estimating_ud.regions import AUTOSOMES, FIGURE_REGIONS, QUALITY_THRESHOLD, QUALITY_WINDOW
from estimating_ud.stages import constraint as constraint_stage
from estimating_ud.stages import mutability as mutability_stage

SUBMODEL = "trinuc"
NEUTRAL = "quality"
# Length of the haploid Human genome the eight regions are compared with
HAPLOID_GENOME = 3.2 * 10**9
# The genic regions that are neither coding nor intergenic: their share of U_obs is reported
GENIC_NONCODING_REGIONS = ["intronsAR", "introns", "utr3", "utr5"]

PERCHROMOSOME_COLUMNS = ["Region", "Chromosome", "Constraint", "Constraint_used", "UT", "Uobs"]
SUMMARY_COLUMNS = [
    "Uobs",  # the estimate: sum of U_obs over all regions and chromosomes
    "total_numb_sites",  # length of the eight regions
    "sites_constraint_estimate",  # every counted position: all ten regions of ud human-triplets
    "fraction_of_sites_constraint_estimate",  # total_numb_sites / sites_constraint_estimate
    "fraction_of_haploid_genome",  # total_numb_sites / HAPLOID_GENOME
    "mean_mutation_rate",  # of the eight regions, weighted by length
    "UT",  # U_T of the eight regions: sum over all regions and chromosomes
    "Udregion_fraction_genic_noncoding",  # share of U_obs in GENIC_NONCODING_REGIONS
]


def table_paths(tables_dir: Path) -> dict[str, Path]:
    tables_dir = Path(tables_dir)
    label = mutability_stage.LABEL
    return {
        "perchromosome": tables_dir / f"Uobs_perregion_perchromosome_{label}.csv",
        "perregion": tables_dir / f"Uobs_perregion_{label}.csv",
        "summary": tables_dir / f"Uobs_summary_{label}.csv",
    }


def per_chromosome(
    constraint: pd.DataFrame, ut: pd.DataFrame, chromosomes=tuple(AUTOSOMES), regions=tuple(FIGURE_REGIONS)
) -> pd.DataFrame:
    """U_obs of every region and chromosome.

    ``constraint`` holds ``Region, Chromosome, Constraint`` and ``ut`` holds ``Region, Chromosome, UT``,
    both with ``Chromosome`` as text. Chromosomes of ``constraint`` outside ``chromosomes`` are dropped
    and a negative constraint is used as 0 (``constraint.used_constraint``).
    Every region and chromosome must be in both tables.
    """
    constraint = constraint_stage.used_constraint(constraint, chromosomes)
    table = constraint.merge(ut[["Region", "Chromosome", "UT"]], on=["Region", "Chromosome"], validate="one_to_one")
    expected = len(regions) * len(chromosomes)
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
    uobs_perchromosome: pd.DataFrame, uobs_perregion: pd.DataFrame, ut_perchromosome: pd.DataFrame, sites_constraint_estimate: int
) -> pd.DataFrame:
    """One row with the totals (:data:`SUMMARY_COLUMNS`).

    ``Uobs`` is the sum over regions and chromosomes. ``sites_constraint_estimate`` is the number of positions
    of all ten regions of ``ud human-triplets``, the denominator of ``fraction_of_sites_constraint_estimate``.
    """
    uobs = uobs_perchromosome["Uobs"].sum()
    if not np.isclose(uobs, uobs_perregion["Udregion"].sum()):
        msg = "the sum of U_obs per region and chromosome is not the sum of U_obs per region"
        raise ValueError(msg)
    total_numb_sites = sum(uobs_perregion["total_numb_sites"])
    genic_noncoding = uobs_perregion["Region"].isin(GENIC_NONCODING_REGIONS)
    row = {
        "Uobs": uobs,
        "total_numb_sites": total_numb_sites,
        "sites_constraint_estimate": sites_constraint_estimate,
        "fraction_of_sites_constraint_estimate": total_numb_sites / sites_constraint_estimate,
        "fraction_of_haploid_genome": total_numb_sites / HAPLOID_GENOME,
        "mean_mutation_rate": sum(ut_perchromosome["mean_mutation_rate"] * ut_perchromosome["numb_sites"])
        / sum(ut_perchromosome["numb_sites"]),
        "UT": ut_perchromosome["UT"].sum(),
        "Udregion_fraction_genic_noncoding": uobs_perregion.loc[genic_noncoding, "Udregion_fraction"].sum(),
    }
    return pd.DataFrame([row], columns=SUMMARY_COLUMNS)


def run(
    tables_dir: Path,
    window: int = QUALITY_WINDOW,
    threshold: float = QUALITY_THRESHOLD,
    chromosomes=tuple(AUTOSOMES),
) -> list[Path]:
    """Read the constraint and ``ud mutability`` tables in ``tables_dir``; write the three U_obs tables there."""
    tables_dir = Path(tables_dir)
    constraint_csv = constraint_stage.table_paths(tables_dir, SUBMODEL, NEUTRAL, window, threshold)["constraint"]
    inputs = mutability_stage.table_paths(tables_dir)
    for path in (constraint_csv, *inputs.values()):
        if not path.is_file():
            msg = f"{path} is missing: run ud constraint --neutral {NEUTRAL} and ud mutability first"
            raise FileNotFoundError(msg)

    constraint = pd.read_csv(constraint_csv, dtype={"Chromosome": str})
    ut_perchromosome = pd.read_csv(inputs["ut_perchromosome"], dtype={"Chromosome": str})
    # the first column of these two tables is a row number
    numb_sites = pd.read_csv(inputs["length_perregion"], index_col=0)
    ut = pd.read_csv(inputs["ut_perregion"], index_col=0)
    mut_rates = constraint_stage.load_mean_sem(inputs["mutrate_mean_sem"])["mean"].rename("Mut_rates").reset_index()
    sites_constraint_estimate = pd.read_csv(inputs["mutability"])["numb_sites"].sum()

    uobs_perchromosome = per_chromosome(constraint, ut_perchromosome, chromosomes)
    uobs_perregion = per_region(uobs_perchromosome, numb_sites, ut, mut_rates)
    totals = summary(uobs_perchromosome, uobs_perregion, ut_perchromosome, sites_constraint_estimate)

    paths = table_paths(tables_dir)
    uobs_perchromosome.to_csv(paths["perchromosome"], index=False)
    uobs_perregion.to_csv(paths["perregion"], index=False)
    totals.to_csv(paths["summary"], index=False)
    return list(paths.values())
