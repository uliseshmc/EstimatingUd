"""From the mean relative mutability of a set of positions to a mutation rate per site and to U_T.

One constant turns the relative mutability (:mod:`estimating_ud.oman_model`) into a mutation rate
per site and generation, chosen so that the mean over every position of the table given, weighted
by length, is :data:`PERSITE_MU`. ``U_T = 2 x mutation rate x length``.

Nothing here knows a chromosome, a path or which positions were counted: the functions take a
table with the columns ``mean_mutability`` and ``numb_sites``.
:mod:`estimating_ud.by_chromosome.mutability` builds that table per region and chromosome and
writes the tables computed from the rates.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

# Mean mutation rate per site and generation. Written as the notebooks had it: 1.34 * 10**-8 is
# 1.3400000000000001e-08 in floating point, one unit in the last place above the literal 1.34e-8.
PERSITE_MU = 1.34 * 10 ** (-8)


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
