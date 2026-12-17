"""Stage 4: fit the substitution models and pickle the results.

Which model an alignment gets is said in :mod:`estimating_ud.fitting`:
single-nucleotide, ``GN`` with ``time_het="max"`` and Orangutan as a discrete edge;
trinucleotide cds, ``GNC_CpG_ss`` with every parameter independent;
trinucleotide non-cds, ``GT_CpG_ss`` with ``omega`` fixed at 1.

A non-cds region is fitted on the alignment stage 3 filtered with ``flank`` columns removed on each
side of every gap, and its pickle carries the same label (``<fit>_lh_gapflank_<x>bpomitted.pickle``).
cds is fitted on the alignment of stage 1 and its pickle has no label, whatever the flank.
"""

from __future__ import annotations

import pickle
from pathlib import Path

from cogent3 import load_aligned_seqs

# the models and the fit itself are in estimating_ud.fitting; the names stay importable from here
from estimating_ud.fitting import (  # noqa: F401
    fit_alignment,
    model_for,
    singlent_model,
    trinuc_model_cds,
    trinuc_model_noncds,
)
from estimating_ud.regions import GAP_FLANK, REGIONS, check_flank, filtered_fasta, fit_pickle


def run(chrm: str, submodel: str, data_root: Path, regions=tuple(REGIONS), flank: int = GAP_FLANK) -> list[Path]:
    check_flank(flank)
    written = []
    for region in regions:
        aln = load_aligned_seqs(str(filtered_fasta(data_root, region, chrm, submodel, flank)), moltype="dna")
        result = fit_alignment(aln, region, submodel)

        file_out = fit_pickle(data_root, region, chrm, submodel, flank)
        file_out.parent.mkdir(parents=True, exist_ok=True)
        with open(file_out, "wb") as out:
            out.write(pickle.dumps(result))
        written.append(file_out)
    return written
