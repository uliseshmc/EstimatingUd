"""The stages that belong to no one analysis: the BED files of the genomic regions (``regions_bed``).
Each exposes ``run(...)`` with plain arguments; the CLI in :mod:`estimating_ud.cli` only parses
options and calls these functions. The stages of the analysis by chromosome are in
:mod:`estimating_ud.by_chromosome`, the sperm methylation tables in
:mod:`estimating_ud.deSenaMethylation`.
"""
