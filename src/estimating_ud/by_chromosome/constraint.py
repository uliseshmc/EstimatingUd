"""Stage 5: expected number of substitutions (ENS) on the Human edge and constraint.

For every region and chromosome the ENS is computed under the region's own fitted rate
matrix and under the ``intergenicAR`` matrix of the same chromosome (``selfQ`` 1 and 0 in
the ENS table). ``constraint = (ENS_IGAR - ENS) / ENS_IGAR``. ``intergenicAR`` itself appears
in the ENS table as ``IGAR``.

The neutral ``intergenicAR`` matrix is one of two fits (``neutral``):

``main``     the stage 4 fit, ``intergenicAR/chrm<chr>/sm_output/<fit>_lh.pickle``. Tables
             ``<label>_ENS.csv``, ``<label>_constraint.csv`` and ``<label>_constraint_mean_sem.csv``.
``quality``  the fit of the sp_score-filtered alignment written by ``ud quality fit-spscore``,
             ``intergenicAR/quality_aligned_chrm<chr>/sm_output/trinucleotide_lh_window<W>_qualitythreshold<T>.pickle``.
             It exists for the trinucleotide model only. The same three tables, with
             ``_qualityneutral_window<W>_qualitythreshold<T>`` before the extension. The rate
             matrix and motif probabilities of every other region are those of stage 4 in both cases.

The ``IGAR`` rows of the ``quality`` ENS table hold the same ENS as the table of
``ud quality ens-spscore`` (``trinuc_ENS_spscore_*.csv``), which lists the neutral fit alone.

``flank`` is the gap flank of stage 3. The fits and alignment lengths of the non-cds regions,
intergenicAR included, are those of that flank, and the tables carry its label at the end of the
name (``<label>_ENS_gapflank_<x>bpomitted.csv``); cds is the fit of stage 1 in every case. With the
``main`` neutral the regions and the neutral reference went through the same filter. The ``quality``
neutral is no longer used (2026-12-15): it pairs regions filtered with the gap flank with an
intergenicAR filtered by sp_score windows. ``flank=None`` names the tables of the filter without
a flank, which ``ud uobs`` still reads (docs/todo.md).

The ENS and constraint tables hold every chromosome of the run (1-22 and X by default) with the
constraint as computed. The mean/SEM table, and U_obs (``ud uobs``), use the constraint of
:func:`used_constraint`: chromosomes 1-22 only, a negative constraint counted as 0.
"""

from __future__ import annotations

import pickle
import re
from pathlib import Path

import cogent3
import numpy as np
import pandas as pd
from cogent3.maths.matrix_exponential_integration import expected_number_subs

from estimating_ud.regions import (
    AUTOSOMES,
    CHROMOSOMES_NO_Y,
    CONSTRAINT_REGIONS,
    GAP_FLANK,
    NEUTRAL_REGION,
    QUALITY_THRESHOLD,
    QUALITY_WINDOW,
    RESULTS_LABEL,
    SUBMODELS,
    alnstat_path,
    fit_pickle,
    gapflank_label,
    quality_pickle,
)

STOP_CODON_PSEUDOCOUNT = 1e-12
NEUTRALS = ("main", "quality")
QUALITY_SUBMODEL = "trinuc"  # the only model the sp_score-filtered intergenicAR alignment is fitted with


def check_neutral(neutral: str, submodel: str) -> str:
    if neutral not in NEUTRALS:
        msg = f"neutral must be one of {', '.join(NEUTRALS)}, not {neutral!r}"
        raise ValueError(msg)
    if neutral == "quality" and submodel != QUALITY_SUBMODEL:
        msg = f"the quality neutral reference exists for the {QUALITY_SUBMODEL} model only, not for {submodel!r}"
        raise ValueError(msg)
    return neutral


def neutral_tag(neutral: str, window: int = QUALITY_WINDOW, threshold: float = QUALITY_THRESHOLD) -> str:
    """What the table names carry before the extension: nothing for ``main``."""
    if neutral == "main":
        return ""
    return f"_qualityneutral_window{window}_qualitythreshold{threshold}"


def table_paths(
    tables_dir: Path,
    submodel: str,
    neutral: str = "main",
    window: int = QUALITY_WINDOW,
    threshold: float = QUALITY_THRESHOLD,
    flank: int | None = None,
) -> dict[str, Path]:
    """The ENS, constraint and mean/SEM tables of one submodel, neutral reference and gap flank.

    Without ``flank`` they are the tables of the filter without a flank.
    """
    tag = neutral_tag(check_neutral(neutral, submodel), window, threshold) + gapflank_label(flank)
    label = RESULTS_LABEL[submodel]
    return {
        "ens": Path(tables_dir) / f"{label}_ENS{tag}.csv",
        "constraint": Path(tables_dir) / f"{label}_constraint{tag}.csv",
        "mean_sem": Path(tables_dir) / f"{label}_constraint_mean_sem{tag}.csv",
    }


def parse_alignment_length(s: str, fmt: str = "{:.6e}") -> str:
    """Parse "alignment length: X" and return X formatted (scientific notation by default)."""
    m = re.search(r"alignment\s*length\s*:\s*([0-9]+(?:\.[0-9]+)?)", s, re.I)
    if not m:
        msg = f"Can't parse alignment length from: {s!r}"
        raise ValueError(msg)
    return fmt.format(float(m.group(1)))


def get_aln_length(data_root: Path, region: str, chrm: str, submodel: str, flank: int | None = None) -> str:
    return parse_alignment_length(alnstat_path(data_root, region, chrm, submodel, flank).read_text().strip())


def trinuc_alphabet():
    """All 64 trinucleotides, in cogent3 order; used to pad the stop codons into cds motif probs."""
    return cogent3.get_moltype("dna").alphabet.get_kmer_alphabet(3)


def load_fit(data_root: Path, region: str, chrm: str, submodel: str, flank: int | None = None):
    with open(fit_pickle(data_root, region, chrm, submodel, flank), "rb") as infile:
        return pickle.load(infile)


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


def neutral_edge(
    data_root: Path,
    chrm: str,
    submodel: str,
    neutral: str = "main",
    window: int = QUALITY_WINDOW,
    threshold: float = QUALITY_THRESHOLD,
    flank: int | None = GAP_FLANK,
):
    """(motif probabilities, Human-edge rate matrix, alignment length) of the neutral intergenicAR fit.

    ``flank`` selects the stage 4 fit of the ``main`` neutral; the ``quality`` fit has none.

    The length is the formatted text of the ``_alnstat.txt`` file for ``main`` and the length of
    the alignment kept in the pickle, an integer, for ``quality``: no ``_alnstat.txt`` is written
    for the sp_score-filtered alignment (same source as ``ud quality ens-spscore``). The fit is
    not kept: its alignment is large and nothing else of it is read.
    """
    if check_neutral(neutral, submodel) == "quality":
        with open(quality_pickle(data_root, NEUTRAL_REGION, chrm, window, threshold), "rb") as infile:
            igar = pickle.load(infile)
        aln_length = len(igar.alignment)
    else:
        igar = load_fit(data_root, NEUTRAL_REGION, chrm, submodel, flank)
        aln_length = get_aln_length(data_root, NEUTRAL_REGION, chrm, submodel, flank)
    mprobs, Q = human_edge(igar)
    return mprobs, Q, aln_length


def compute(
    data_root: Path,
    submodel: str,
    chromosomes=tuple(CHROMOSOMES_NO_Y),
    regions=tuple(CONSTRAINT_REGIONS),
    neutral: str = "main",
    window: int = QUALITY_WINDOW,
    threshold: float = QUALITY_THRESHOLD,
    flank: int | None = GAP_FLANK,
):
    """Return (ENS table, constraint table) as DataFrames for one submodel, neutral reference and gap flank."""
    check_neutral(neutral, submodel)
    alphabet = trinuc_alphabet()
    rows_ens, rows_constraint = [], []
    for chrm in chromosomes:
        mprobs_igar, Q_igar, igar_length = neutral_edge(data_root, chrm, submodel, neutral, window, threshold, flank)
        rows_ens.append(
            {
                "Region": "IGAR",
                "Chromosome": chrm,
                "selfQ": 1,
                "ENS": expected_number_subs(mprobs_igar, Q_igar, t=1.0),
                "aln_length": igar_length,
            }
        )
        for region in regions:
            aln_length = get_aln_length(data_root, region, chrm, submodel, flank)
            ENS, ENS_igar = region_ens(load_fit(data_root, region, chrm, submodel, flank), region, submodel, Q_igar, alphabet)
            rows_ens.append({"Region": region, "Chromosome": chrm, "selfQ": 1, "ENS": ENS, "aln_length": aln_length})
            rows_ens.append({"Region": region, "Chromosome": chrm, "selfQ": 0, "ENS": ENS_igar, "aln_length": aln_length})
            rows_constraint.append({"Region": region, "Chromosome": chrm, "Constraint": calculate_constraint(ENS, ENS_igar)})

    ens = pd.DataFrame(rows_ens, columns=["Region", "Chromosome", "selfQ", "ENS", "aln_length"])
    constraint = pd.DataFrame(rows_constraint, columns=["Region", "Chromosome", "Constraint"])
    return ens, constraint


def used_constraint(table: pd.DataFrame, chromosomes=tuple(AUTOSOMES)) -> pd.DataFrame:
    """The constraint as every summary uses it: the rows of ``chromosomes`` (1-22), a negative value counted as 0.

    ``table`` is a constraint table (``Region, Chromosome, Constraint``). Rows of other chromosomes
    (X) are dropped and the column ``Constraint_used`` is added; ``Constraint`` is left as computed.
    The mean/SEM tables of this stage and U_obs both go through here, so they use the same values.
    """
    table = table[table["Chromosome"].astype(str).isin(list(chromosomes))].copy()
    table["Constraint_used"] = table["Constraint"].clip(lower=0)
    return table


def mean_sem(table: pd.DataFrame, column: str = "Constraint") -> pd.Series:
    """Mean and SEM of ``column`` over chromosomes, per region: a plain mean, not weighted by length.

    The result is indexed by (statistic, Region). :func:`write_mean_sem` and :func:`load_mean_sem`
    are its writer and reader.
    """
    return table.groupby(["Region"])[column].agg(["mean", "sem"]).unstack()


def constraint_mean_sem(table: pd.DataFrame, chromosomes=tuple(AUTOSOMES)) -> pd.Series:
    """:func:`mean_sem` of the constraint of :func:`used_constraint`: chromosomes 1-22, negative values at 0."""
    return mean_sem(used_constraint(table, chromosomes), "Constraint_used")


def write_mean_sem(stats: pd.Series, path: Path) -> None:
    """Write :func:`mean_sem`: the header is ``,Region,0`` and every row is ``mean|sem,<region>,<value>``."""
    stats.to_csv(path)


def load_mean_sem(path: Path) -> pd.DataFrame:
    """Read a ``*_mean_sem.csv`` table: one row per region, columns ``mean`` and ``sem``."""
    stats = pd.read_csv(path, index_col=[0, 1]).iloc[:, 0]
    return stats.unstack(0)[["mean", "sem"]]


def run(
    data_root: Path,
    tables_dir: Path,
    submodels=None,
    chromosomes=tuple(CHROMOSOMES_NO_Y),
    neutral: str = "main",
    window: int = QUALITY_WINDOW,
    threshold: float = QUALITY_THRESHOLD,
    flank: int | None = GAP_FLANK,
) -> list[Path]:
    """Write the ENS, constraint and mean/SEM tables of every submodel; return their paths.

    The tables are those of the fits of ``flank`` and carry its label.

    ``submodels`` defaults to both for the ``main`` neutral reference and to the trinucleotide
    model for ``quality``, which has no other. The mean/SEM table is that of
    :func:`constraint_mean_sem`; it is not written when the run holds none of chromosomes 1-22.
    """
    if not submodels:
        submodels = tuple(SUBMODELS) if neutral == "main" else (QUALITY_SUBMODEL,)
    for submodel in submodels:
        check_neutral(neutral, submodel)  # before any fit is loaded
    tables_dir = Path(tables_dir)
    tables_dir.mkdir(parents=True, exist_ok=True)
    written = []
    for submodel in submodels:
        ens, constraint = compute(data_root, submodel, chromosomes, neutral=neutral, window=window, threshold=threshold, flank=flank)
        paths = table_paths(tables_dir, submodel, neutral, window, threshold, flank)
        ens.to_csv(paths["ens"], index=False)
        constraint.to_csv(paths["constraint"], index=False)
        stats = constraint_mean_sem(constraint)
        if stats.empty:  # X alone: there is nothing to average
            del paths["mean_sem"]
        else:
            write_mean_sem(stats, paths["mean_sem"])
        written.extend(paths.values())
    return written
