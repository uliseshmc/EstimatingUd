"""Mutation rates and U_T of every region, from the trinucleotide counts of its Human sequence.

There are two sets of positions the trinucleotides are counted on (docs/human_seqtodo_plan.md), and
every function that reads or names a table is told which one is meant (:func:`sites_of`):

``wholegenome``          "U_T across the whole genome", label ``_UTwholegenome``. Counted on the
                         blocks of the Human genome by ``ud human-triplets``
                         (``<data root>/human_triplets/``), the eleven regions of
                         ``triplet_coords.REGIONS``. Nine of them get a U_T: the regions that have a
                         constraint. These positions do not depend on the filter of stage 3: the
                         sites take no gap flank.
``sitesin_trinucmodel``  "U_T on the sites in the trinucleotide model", label
                         ``_sitesin_trinucmodel_gapflank_<x>bpomitted``. Counted on the filtered
                         alignments by ``ud triplets-sitesin-trinucmodel --gap-flank <x>``
                         (``<data root>/human_triplets_sitesin_trinucmodel_gapflank_<x>bpomitted/``):
                         the nine regions that have a constraint, ``intergenic_RNA`` among them, and
                         nothing else. These positions are those of one gap flank, which the sites
                         must be given; it is in the name of everything read and written.

Which regions get a U_T is said per set of sites (``Sites.ut_regions``). The tables of the sites in
the trinucleotide model without a gap-flank label (eight regions, counted on 2026-12-08 on the
alignments of the filter without a flank) are written and read by nothing any more.

The counts are turned into mutation rates with the trinucleotide mutability model of Oman et al.
2022 (:mod:`estimating_ud.oman_model`). Chromosomes 1-22; X is left out.

1. :func:`mutability_table`. For every region and chromosome, the mean relative mutability of its
   trinucleotides, ``sum(count x mutability) / sum(count)``, and its length. Every region of the
   count tables: across the whole genome, ``intergenicAR`` and ``other`` enter the constant of step 2
   and get no U_T. On the sites in the trinucleotide model the count tables are first compared with
   the alnstat files of the alignments in the store (:func:`check_counted_alignments`).
2. :func:`mutation_rates`. One constant turns the relative mutability into a mutation rate per
   site and generation, chosen so that the mean over every counted position (every region of the
   count tables, weighted by length) is :data:`PERSITE_MU`. ``U_T = 2 x mutation rate x length``: the
   length is used, not the number of trinucleotides counted, which is two fewer per block.
3. Tables of the regions of the sites that have a constraint (``Sites.ut_regions``): mean and SEM
   of the mutation rate over chromosomes (a plain mean, not weighted by length), U_T per region and
   chromosome, and U_T and length per region with their share of the total over those regions.

``ud mutability --sites <sites>`` writes five tables, all with the label of the sites:

    mutability_motiflength3_<label>.csv                   step 1
    average_mutrates_motiflength3_mean_sem_<label>.csv    step 3, layout of ``constraint.mean_sem``
    UT_perregion_perchromosome_motiflength3_<label>.csv   step 3
    UT_perregion_motiflength3_<label>.csv                 step 3 (first column: row number)
    length_perregion_<label>.csv                          step 3 (first column: row number)
"""

from __future__ import annotations

import functools
from pathlib import Path
from typing import Callable, NamedTuple

import numpy as np
import pandas as pd

from estimating_ud import blocks_sitesin_trinucmodel, oman_model, triplet_coords, triplet_counts
from estimating_ud.regions import (
    AUTOSOMES,
    CONSTRAINT_REGION_LABELS,
    alnstat_path,
    check_flank,
    gapflank_label,
    human_triplets_csv,
    human_triplets_sitesin_trinucmodel_csv,
    read_alnstat,
)
from estimating_ud.stages.constraint import mean_sem, write_mean_sem

MOTIF_LENGTH = 3
# the model whose filtered alignments the sites in the trinucleotide model are the positions of
SUBMODEL = "trinuc"


class Sites(NamedTuple):
    """One set of positions the trinucleotides are counted on."""

    name: str  # the value of --sites
    label: str  # in the name of every table and figure
    regions: tuple[str, ...]  # the rows of every count table, in order
    ut_regions: tuple[str, ...]  # those of them that get a U_T (they have a constraint), in the order of the figures
    counts_csv: Callable[[Path, str], Path] | None  # (data root, chromosome) -> count table
    counts_command: str  # the command that writes the count tables
    # the gap flank of stage 3 the positions are those of; None where they do not depend on the filter
    flank: int | None = None

    @property
    def table_label(self) -> str:
        """The end of the name of every U_T table: the label, and the gap flank where the positions have one."""
        return self.label + gapflank_label(self.flank)


WHOLE_GENOME = Sites(
    "wholegenome",
    "UTwholegenome",
    tuple(triplet_coords.REGIONS),
    # every region with a constraint, intergenic_RNA included; intergenicAR and other get no U_T
    tuple(CONSTRAINT_REGION_LABELS),
    human_triplets_csv,
    "ud human-triplets",
)
# What the sites in the trinucleotide model are whatever the gap flank. Not a set of sites yet: it
# names no count table. :func:`sites_of` gives the sites of one flank.
_SITES_IN_TRINUCMODEL = Sites(
    "sitesin_trinucmodel",
    "sitesin_trinucmodel",
    tuple(blocks_sitesin_trinucmodel.REGIONS),
    tuple(CONSTRAINT_REGION_LABELS),  # every region it counts
    None,
    "ud triplets-sitesin-trinucmodel",
)
_KINDS = {sites.name: sites for sites in (WHOLE_GENOME, _SITES_IN_TRINUCMODEL)}
SITES = tuple(_KINDS)  # the values of --sites
for _sites in _KINDS.values():
    if not set(_sites.ut_regions) <= set(_sites.regions):
        msg = f"{_sites.name}: a region that is to get a U_T is not in its count tables"
        raise ValueError(msg)


def _kind(name: str) -> Sites:
    if name not in _KINDS:
        msg = f"sites must be one of {', '.join(_KINDS)}: {name!r}"
        raise ValueError(msg)
    return _KINDS[name]


def depends_on_filter(name: str) -> bool:
    """True if the positions of the sites ``name`` are those of one gap flank of stage 3."""
    return _kind(name) is _SITES_IN_TRINUCMODEL


def sites_of(name: str, flank: int | None = None) -> Sites:
    """The :class:`Sites` called ``name``. There is no default name: a table is never read or named without it.

    ``flank`` is the gap flank of stage 3. The sites in the trinucleotide model must be given one:
    their count tables, their U_T tables and the alignments they are checked against all carry it.
    The whole genome must be given none: its positions are the annotated ones, whatever the filter.
    """
    kind = _kind(name)
    if not depends_on_filter(name):
        if flank is not None:
            msg = f"the sites {name} do not depend on the filter of stage 3: they take no gap flank (got {flank!r})"
            raise ValueError(msg)
        return kind
    if flank is None:
        msg = f"the sites {name} are the positions of the alignments of one gap flank: say which"
        raise ValueError(msg)
    check_flank(flank)
    return kind._replace(
        counts_csv=functools.partial(human_triplets_sitesin_trinucmodel_csv, flank=flank),
        counts_command=f"{kind.counts_command} --gap-flank {flank}",
        flank=flank,
    )


def label_of(name: str) -> str:
    """The label of the sites ``name`` without a gap flank: ``UTwholegenome`` or ``sitesin_trinucmodel``."""
    return _kind(name).label


def counted_regions(name: str) -> tuple[str, ...]:
    """The regions of the count tables of the sites ``name``, in the order of their rows."""
    return _kind(name).regions


def ut_regions(name: str) -> tuple[str, ...]:
    """The regions of the sites ``name`` that get a U_T, in the order of the figures."""
    return _kind(name).ut_regions


def region_labels(sites: str) -> dict[str, str]:
    """The regions of ``sites`` that get a U_T, in the order of the figures, with the names shown there."""
    return {region: CONSTRAINT_REGION_LABELS[region] for region in ut_regions(sites)}


# Mean mutation rate per site and generation. Written as the notebooks had it: 1.34 * 10**-8 is
# 1.3400000000000001e-08 in floating point, one unit in the last place above the literal 1.34e-8.
PERSITE_MU = 1.34 * 10 ** (-8)

MUTABILITY_COLUMNS = ["Region", "Chromosome", "sitesTimesMutability", "mean_mutability", "numb_motifs", "numb_sites"]


def table_paths(tables_dir: Path, sites: str, flank: int | None = None) -> dict[str, Path]:
    """The five tables of ``ud mutability --sites <sites>``; ``flank`` as in :func:`sites_of`."""
    tables_dir = Path(tables_dir)
    label = sites_of(sites, flank).table_label
    return {
        "mutability": tables_dir / f"mutability_motiflength{MOTIF_LENGTH}_{label}.csv",
        "mutrate_mean_sem": tables_dir / f"average_mutrates_motiflength{MOTIF_LENGTH}_mean_sem_{label}.csv",
        "ut_perchromosome": tables_dir / f"UT_perregion_perchromosome_motiflength{MOTIF_LENGTH}_{label}.csv",
        "ut_perregion": tables_dir / f"UT_perregion_motiflength{MOTIF_LENGTH}_{label}.csv",
        "length_perregion": tables_dir / f"length_perregion_{label}.csv",
    }


def check_counted_alignments(data_root: Path, chromosome: str, counts: pd.DataFrame, spec: Sites, file_in: Path) -> None:
    """Raise unless a count table of the sites in the trinucleotide model is of the alignments now in the store.

    ``counts`` is the table of one chromosome, indexed by region. Its ``aln_length`` column is the
    number of columns of the filtered alignment each row was counted on; it must be the length the
    alnstat file of that alignment states today (for cds the file of stage 1, for every other region
    the one of the gap flank of ``spec``). Every region but cds must have counted all of them. A
    count made before stage 1 or stage 3 wrote the alignment again is so refused, since the fits,
    and the constraint, would be of other positions than the U_T.
    """
    if "aln_length" not in counts.columns:
        msg = f"{file_in} has no aln_length column: it was not written by {spec.counts_command}"
        raise ValueError(msg)
    for region in counts.index:
        stated_path = alnstat_path(data_root, region, chromosome, SUBMODEL, spec.flank)
        if not stated_path.is_file():
            msg = f"{stated_path} is missing: the alignment {file_in} was counted on cannot be checked"
            raise FileNotFoundError(msg)
        stated = read_alnstat(stated_path)
        counted_on, length = int(counts.loc[region, "aln_length"]), int(counts.loc[region, "length"])
        if counted_on != stated:
            msg = (
                f"{file_in}, {region}: counted on an alignment of {counted_on} columns, but {stated_path} says {stated}. "
                f"The alignment was written again: run {spec.counts_command} --chrm {chromosome} again"
            )
            raise ValueError(msg)
        if region != "cds" and length != counted_on:
            msg = f"{file_in}, {region}: {length} positions counted of an alignment of {counted_on} columns"
            raise ValueError(msg)
        if length > counted_on:
            msg = f"{file_in}, {region}: {length} positions counted, more than the {counted_on} columns of its alignment"
            raise ValueError(msg)


def mutability_table(data_root: Path, sites: str, flank: int | None = None, chromosomes=tuple(AUTOSOMES)) -> pd.DataFrame:
    """Step 1: mean relative mutability and length of every region on every chromosome.

    ``numb_motifs`` is the number of trinucleotides counted and ``numb_sites`` the length of the
    region. The products are added with the built-in ``sum``, in the order of
    ``triplet_counts.TRINUCLEOTIDES``. ``flank`` as in :func:`sites_of`; with one, every count table
    must be of the alignments now in ``data_root`` (:func:`check_counted_alignments`).
    """
    spec = sites_of(sites, flank)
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
            msg = (
                f"{file_in}: expected one row per region, in the order {', '.join(all_regions)}; "
                f"it holds {', '.join(map(str, counts.index))}. Run {spec.counts_command} --chrm {chromosome} again "
                "if the regions have changed since it was written"
            )
            raise ValueError(msg)
        if spec.flank is not None:
            check_counted_alignments(data_root, chromosome, counts, spec, file_in)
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


def figure_regions(rates: pd.DataFrame, regions) -> pd.DataFrame:
    """The rows of ``regions`` (``Sites.ut_regions``: those that get a U_T); every one of them on every chromosome."""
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


def summary_tables(mutability: pd.DataFrame, sites: str, persite_mu: float = PERSITE_MU) -> dict[str, pd.DataFrame | pd.Series]:
    """Steps 2 and 3 from the table of step 1 of ``sites``; the keys are those of :func:`table_paths`."""
    table = figure_regions(mutation_rates(mutability, persite_mu), ut_regions(sites))
    return {
        "mutrate_mean_sem": mutrate_mean_sem(table),
        "ut_perchromosome": ut_perchromosome(table),
        "ut_perregion": ut_perregion(table),
        "length_perregion": length_perregion(table),
    }


def run(data_root: Path, tables_dir: Path, sites: str, flank: int | None = None, chromosomes=tuple(AUTOSOMES)) -> list[Path]:
    """Write the five tables of ``sites`` into ``tables_dir``; return their paths. ``flank`` as in :func:`sites_of`."""
    paths = table_paths(tables_dir, sites, flank)
    mutability = mutability_table(data_root, sites, flank, chromosomes)
    Path(tables_dir).mkdir(parents=True, exist_ok=True)
    tables = summary_tables(mutability, sites)

    mutability.to_csv(paths["mutability"], index=False)
    write_mean_sem(tables["mutrate_mean_sem"], paths["mutrate_mean_sem"])
    tables["ut_perchromosome"].to_csv(paths["ut_perchromosome"], index=False)
    # these two keep the row number as their first column: the layout the tables have always had
    tables["ut_perregion"].to_csv(paths["ut_perregion"])
    tables["length_perregion"].to_csv(paths["length_perregion"])
    return list(paths.values())
