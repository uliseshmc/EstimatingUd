"""The analysis by chromosome: one fit and one constraint per region and chromosome, then the mean
over chromosomes 1-22.

One module per pipeline stage. Each exposes ``run(...)`` with plain arguments; the CLI in
:mod:`estimating_ud.cli` only parses options and calls these functions. The calculations that do
not depend on the chromosome are outside this package (:mod:`estimating_ud.fitting`,
:mod:`estimating_ud.ens`, :mod:`estimating_ud.mutation`); nothing outside it, but the CLI, imports
from it.
"""
