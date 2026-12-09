"""Mutation rates and U_T of every region, from the trinucleotide counts of its Human sequence.

There are two sets of positions the trinucleotides are counted on (docs/human_seqtodo_plan.md), and
every function that reads or names a table is told which one is meant (:data:`SITES`):

``wholegenome``          "U_T across the whole genome", label ``_UTwholegenome``. Counted on the
                         blocks of the Human genome by ``ud human-triplets``
                         (``<data root>/human_triplets/``), the ten regions of ``triplet_coords.REGIONS``.
``sitesin_trinucmodel``  "U_T on the sites in the trinucleotide model", label ``_sitesin_trinucmodel``.
                         Counted on the blocks of the filtered alignments by
                         ``ud triplets-sitesin-trinucmodel``
                         (``<data root>/human_triplets_sitesin_trinucmodel/``), the eight regions
                         that have a constraint.

The counts are turned into mutation rates with the trinucleotide mutability model of Oman et al.
2022 (:mod:`estimating_ud.oman_model`). Chromosomes 1-22; X is left out.

1. :func:`mutability_table`. For every region and chromosome, the mean relative mutability of its
   trinucleotides, ``sum(count x mutability) / sum(count)``, and its length. Every region of the
   count tables: across the whole genome, ``intergenicAR`` and ``other`` enter the constant of step 2.
2. :func:`mutation_rates`. One constant turns the relative mutability into a mutation rate per
   site and generation, chosen so that the mean over every counted position (every region of the
   count tables, weighted by length) is :data:`PERSITE_MU`. ``U_T = 2 x mutation rate x length``: the
   length is used, not the number of trinucleotides counted, which is two fewer per block.
3. Tables of the eight regions that have a constraint (``regions.FIGURE_REGIONS``): mean and SEM of
   the mutation rate over chromosomes (a plain mean, not weighted by length), U_T per region and
   chromosome, and U_T and length per region with their share of the total over the eight regions.

``ud mutability --sites <sites>`` writes five tables, all with the label of the sites:

    mutability_motiflength3_<label>.csv                   step 1
    average_mutrates_motiflength3_mean_sem_<label>.csv    step 3, layout of ``constraint.mean_sem``
    UT_perregion_perchromosome_motiflength3_<label>.csv   step 3
    UT_perregion_motiflength3_<label>.csv                 step 3 (first column: row number)
    length_perregion_<label>.csv                          step 3 (first column: row number)
"""

from __future__ import annotations

from pathlib import Path
from typing import Callable, NamedTuple

import numpy as np
import pandas as pd

from estimating_ud import blocks_sitesin_trinucmodel, oman_model, triplet_coords, triplet_counts
from estimating_ud.regions import AUTOSOMES, FIGURE_REGIONS, human_triplets_csv, human_triplets_sitesin_trinucmodel_csv
from estimating_ud.stages.constraint import mean_sem, write_mean_sem

MOTIF_LENGTH = 3


class Sites(NamedTuple):
    """One set of positions the trinucleotides are counted on."""

    name: str  # the value of --sites
    label: str  # in the name of every table and figure
    regions: tuple[str, ...]  # the rows of every count table, in order
    counts_csv: Callable[[Path, str], Path]  # (data root, chromosome) -> count table
    counts_command: str  # the command that writes the count tables


WHOLE_GENOME = Sites("wholegenome", "UTwholegenome", tuple(triplet_coords.REGIONS), human_triplets_csv, "ud human-triplets")
SITES_IN_TRINUCMODEL = Sites(
    "sitesin_trinucmodel",
    "sitesin_trinucmodel",
    tuple(blocks_sitesin_trinucmodel.REGIONS),
    human_triplets_sitesin_trinucmodel_csv,
    "ud triplets-sitesin-trinucmodel",
)
SITES = {sites.name: sites for sites in (WHOLE_GENOME, SITES_IN_TRINUCMODEL)}


def sites_of(name: str) -> Sites:
    """The :class:`Sites` called ``name``. There is no default: a table is never read or named without it."""
    if name not in SITES:
        msg = f"sites must be one of {', '.join(SITES)}: {name!r}"
        raise ValueError(msg)
    return SITES[name]


# Mean mutation rate per site and generation. Written as the notebooks had it: 1.34 * 10**-8 is
# 1.3400000000000001e-08 in floating point, one unit in the last place above the literal 1.34e-8.
PERSITE_MU = 1.34 * 10 ** (-8)

MUTABILITY_COLUMNS = ["Region", "Chromosome", "sitesTimesMutability", "mean_mutability", "numb_motifs", "numb_sites"]


def table_paths(tables_dir: Path, sites: str) -> dict[str, Path]:
    """The five tables of ``ud mutability --sites <sites>``."""
    tables_dir = Path(tables_dir)
    label = sites_of(sites).label
    return {
        "mutability": tables_dir / f"mutability_motiflength{MOTIF_LENGTH}_{label}.csv",
        "mutrate_mean_sem": tables_dir / f"average_mutrates_motiflength{MOTIF_LENGTH}_mean_sem_{label}.csv",
        "ut_perchromosome": tables_dir / f"UT_perregion_perchromosome_motiflength{MOTIF_LENGTH}_{label}.csv",
        "ut_perregion": tables_dir / f"UT_perregion_motiflength{MOTIF_LENGTH}_{label}.csv",
        "length_perregion": tables_dir / f"length_perregion_{label}.csv",
    }


def mutability_table(data_root: Path, sites: str, chromosomes=tuple(AUTOSOMES)) -> pd.DataFrame:
    """Step 1: mean relative mutability and length of every region on every chromosome.

    ``numb_motifs`` is the number of trinucleotides counted and ``numb_sites`` the length of the
    region. The products are added with the built-in ``sum``, in the order of
    ``triplet_counts.TRINUCLEOTIDES``.
    """
    spec = sites_of(sites)
    trinucleotides = list(triplet_counts.TRINUCLEOTIDES)
    model = oman_model.relative_mutability()
    if set(trinucleotides) != set(model):
        msg = "the mutability model and the count tables must hold the same 64 trinucleotides"
        raise ValueError(msg)
    all_regions = list(spec.regions)

    rows = []
    for chromosome in chromosomes:
        # how many times each trinucleotide occurs in every region of this chromosome
        file_in = spec.counts_csv(data_root, chromosome)
        if not file_in.is_file():
            msg = f"{file_in} is missing: run {spec.counts_command} --chrm {chromosome} first"
            raise FileNotFoundError(msg)
        counts = pd.read_csv(file_in, dtype={"Chromosome": str}).set_index("Region")
        if list(counts.index) != all_regions:
            msg = f"{file_in}: expected one row per region, in the order {', '.join(all_regions)}"
            raise ValueError(msg)
        for region in all_regions:
            motifs = {k: int(counts.loc[region, k]) for k in trinucleotides}
            numb_motifs = sum(motifs.values())
            if numb_motifs != counts.loc[region, "n_triplets"]:
                msg = f"{file_in}, {region}: the 64 counts add up to {numb_motifs}, n_triplets is {counts.loc[region, 'n_triplets']}"
                raise ValueError(msg)
            sites_times_mutability = sum(motifs[k] * model[k] for k in trinucleotides)
            rows.append(
                {
                    "Region": region,
                    "Chromosome": chromosome,
                    "sitesTimesMutability": sites_times_mutability,
                    # the sum of relative mutability over the trinucleotides counted: their average
                    "mean_mutability": sites_times_mutability / numb_motifs,
                    "numb_motifs": numb_motifs,
                    "numb_sites": int(counts.loc[region, "length"]),
                }
            )
    return pd.DataFrame(rows, columns=MUTABILITY_COLUMNS)


def normalizer_constant(mutability: pd.DataFrame, persite_mu: float = PERSITE_MU) -> float:
    """The constant ``c`` of ``mutation rate = c x mean_mutability``.

    The mean mutability over all sites of ``mutability`` is the mean of its rows weighted by their
    length; ``c`` makes the mean mutation rate over those sites equal to ``persite_mu``.
    """
    mut_times_length = np.sum(mutability["mean_mutability"] * mutability["numb_sites"])
    total_numb_sites = mutability["numb_sites"].sum()
    mean_mutability = mut_times_length / total_numb_sites
    return persite_mu / mean_mutability


def mutation_rates(mutability: pd.DataFrame, persite_mu: float = PERSITE_MU) -> pd.DataFrame:
    """Step 2: ``mutability`` with the columns ``mean_mutation_rate`` and ``UT`` added, all regions.

    Raises if the mean mutation rate over every counted position is not ``persite_mu``.
    """
    table = mutability.copy()
    constant_mu = normalizer_constant(table, persite_mu)
    table["mean_mutation_rate"] = table["mean_mutability"] * constant_mu
    table["UT"] = 2 * table["mean_mutation_rate"] * table["numb_sites"]

    mean_mutrate = sum(table["mean_mutation_rate"] * table["numb_sites"]) / sum(table["numb_sites"])
    # atol=0: the rates are about 1e-8, the size of the default absolute tolerance of numpy
    if not np.isclose(mean_mutrate, persite_mu, rtol=1e-12, atol=0):
        msg = f"the mean mutation rate over every counted position is {mean_mutrate!r}, not {persite_mu!r}"
        raise ValueError(msg)
    if not np.isclose(table["UT"].sum(), 2 * persite_mu * table["numb_sites"].sum(), rtol=1e-12, atol=0):
        msg = "the sum of U_T over every region is not 2 x persite_mu x the number of counted positions"
        raise ValueError(msg)
    return table


def figure_regions(rates: pd.DataFrame, regions=tuple(FIGURE_REGIONS)) -> pd.DataFrame:
    """The rows of the regions that have a constraint; every one of them on every chromosome."""
    table = rates[rates["Region"].isin(list(regions))].reset_index(drop=True)
    if len(table) != len(regions) * rates["Chromosome"].nunique():
        msg = f"expected every one of {', '.join(regions)} on every chromosome; got {len(table)} rows"
        raise ValueError(msg)
    return table


def mutrate_mean_sem(table: pd.DataFrame) -> pd.Series:
    """Mean and SEM over chromosomes of the mutation rate of every region (plain mean, not weighted by length)."""
    return mean_sem(table[["Region", "Chromosome", "mean_mutation_rate"]], "mean_mutation_rate")


def ut_perchromosome(table: pd.DataFrame) -> pd.DataFrame:
    """U_T of every region and chromosome: ``ud uobs`` multiplies it by the constraint of the same pair."""
    return table[["Region", "Chromosome", "mean_mutation_rate", "numb_sites", "UT"]]


def ut_perregion(table: pd.DataFrame) -> pd.DataFrame:
    """U_T of every region summed over chromosomes, and its share of the total over the regions of ``table``."""
    ut = table[["Region", "Chromosome", "UT"]]
    region_ut = ut.groupby("Region", as_index=False)["UT"].sum()
    region_ut["UT_fraction"] = region_ut["UT"] / ut["UT"].sum()
    return region_ut


def length_perregion(table: pd.DataFrame) -> pd.DataFrame:
    """Length of every region summed over chromosomes, and its share of the total over the regions of ``table``."""
    lengths = table[["Region", "Chromosome", "numb_sites"]]
    region_sites = (
        lengths.groupby("Region", as_index=False)["numb_sites"].sum().rename(columns={"numb_sites": "total_numb_sites"})
    )
    region_sites["fraction_of_total_sites"] = region_sites["total_numb_sites"] / lengths["numb_sites"].sum()
    return region_sites


def summary_tables(mutability: pd.DataFrame, persite_mu: float = PERSITE_MU) -> dict[str, pd.DataFrame | pd.Series]:
    """Steps 2 and 3 from the table of step 1; the keys are those of :func:`table_paths`."""
    table = figure_regions(mutation_rates(mutability, persite_mu))
    return {
        "mutrate_mean_sem": mutrate_mean_sem(table),
        "ut_perchromosome": ut_perchromosome(table),
        "ut_perregion": ut_perregion(table),
        "length_perregion": length_perregion(table),
    }


def run(data_root: Path, tables_dir: Path, sites: str, chromosomes=tuple(AUTOSOMES)) -> list[Path]:
    """Write the five tables of ``sites`` into ``tables_dir``; return their paths."""
    paths = table_paths(tables_dir, sites)
    mutability = mutability_table(data_root, sites, chromosomes)
    Path(tables_dir).mkdir(parents=True, exist_ok=True)
    tables = summary_tables(mutability)

    mutability.to_csv(paths["mutability"], index=False)
    write_mean_sem(tables["mutrate_mean_sem"], paths["mutrate_mean_sem"])
    tables["ut_perchromosome"].to_csv(paths["ut_perchromosome"], index=False)
    # these two keep the row number as their first column: the layout the tables have always had
    tables["ut_perregion"].to_csv(paths["ut_perregion"])
    tables["length_perregion"].to_csv(paths["length_perregion"])
    return list(paths.values())
