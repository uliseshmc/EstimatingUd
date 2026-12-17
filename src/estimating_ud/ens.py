"""Expected number of substitutions (ENS) on the Human edge of a fitted model, and the constraint.

The ENS of a region is computed under its own fitted rate matrix and under the rate matrix of the
neutral reference; ``constraint = (ENS_neutral - ENS) / ENS_neutral``.

Nothing here knows a chromosome, a path or a table: the functions take fitted results and rate
matrices. Stage 5 (:mod:`estimating_ud.by_chromosome.constraint`) loads the fits of every region and
chromosome and calls them.
"""

from __future__ import annotations

import cogent3
import numpy as np
from cogent3.maths.matrix_exponential_integration import expected_number_subs

STOP_CODON_PSEUDOCOUNT = 1e-12


def trinuc_alphabet():
    """All 64 trinucleotides, in cogent3 order; used to pad the stop codons into cds motif probs."""
    return cogent3.get_moltype("dna").alphabet.get_kmer_alphabet(3)


def human_edge(result):
    """(motif probabilities, uncalibrated Human-edge rate matrix) of a fitted model result."""
    mprobs = result.lf.get_param_value("mprobs")
    Q = result.lf.get_rate_matrix_for_edge("Human", calibrated=False)
    return mprobs, Q


def region_ens(result, region: str, submodel: str, Q_igar, alphabet):
    """ENS under the region's own Q and under the intergenicAR Q."""
    mprobs, Q = human_edge(result)
    ENS = expected_number_subs(mprobs, Q, t=1.0)

    if submodel == "trinuc" and region == "cds":
        # Trinucleotide cds models have no stop-codon states, but the IGAR matrix does:
        # pad the three stop codons in with a negligible probability.
        probs = result.lf.get_motif_probs().to_dict()
        freqs = np.array([probs.get(m, STOP_CODON_PSEUDOCOUNT) / (1 + 3 * STOP_CODON_PSEUDOCOUNT) for m in alphabet])
        ENS_igar = expected_number_subs(freqs, Q_igar, t=1.0)
    else:
        ENS_igar = expected_number_subs(mprobs, Q_igar, t=1.0)
    return ENS, ENS_igar


def calculate_constraint(ENS, ENS_neutral):
    return (ENS_neutral - ENS) / ENS_neutral
