"""The sperm CpG methylation tables of GEO series GSE222340 (``docs/deSenaMethylation/methylation_data.md``),
the data of ``<data root>/methylation_coordinates/``.

One module per step, ``methylation_*``. Each exposes ``run(...)`` with plain arguments; the CLI in
:mod:`estimating_ud.cli` only parses options and calls these functions. Nothing outside this
package, but the CLI, imports from it.
"""
