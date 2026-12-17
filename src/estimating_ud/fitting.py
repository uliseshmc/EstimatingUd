"""Which substitution model an alignment is fitted with, and the fit itself.

Single-nucleotide: ``GN`` with ``time_het="max"`` and Orangutan as a discrete edge.
Trinucleotide cds: ``GNC_CpG_ss`` with every parameter independent.
Trinucleotide non-cds: ``GT_CpG_ss`` with ``omega`` fixed at 1.

Nothing here knows a chromosome, a path or a table: :func:`fit_alignment` takes an alignment and
gives the fitted result. Stage 4 (:mod:`estimating_ud.by_chromosome.fit`) loads the alignment of one
region and chromosome, calls it and pickles the result.
"""

from __future__ import annotations

from cogent3 import get_app

from estimating_ud import models
from estimating_ud.regions import check_submodel


def singlent_model():
    return get_app(
        "model",
        "GN",
        time_het="max",
        lf_args={"discrete_edges": ["Orangutan"]},
        optimise_motif_probs=False,
        show_progress=False,
    )


def trinuc_model_cds():
    paramnames = models.GNC_CpG_ss().get_param_list()
    rules = [{"par_name": n, "is_independent": True} for n in paramnames]
    return get_app("model", "GNC_CpG_ss", show_progress=True, param_rules=rules)


def trinuc_model_noncds():
    paramnames = models.GT_CpG_ss().get_param_list()
    rules = [{"par_name": n, "is_independent": True} for n in paramnames if n != "omega"]
    rules.append({"par_name": "omega", "value": 1.0, "is_constant": True})
    return get_app("model", "GT_CpG_ss", show_progress=True, optimise_motif_probs=False, param_rules=rules)


def model_for(region: str, submodel: str):
    check_submodel(submodel)
    if submodel == "singlent":
        return singlent_model()
    return trinuc_model_cds() if region == "cds" else trinuc_model_noncds()


def fit_alignment(aln, region: str, submodel: str):
    return model_for(region, submodel)(aln)
