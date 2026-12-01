#!/usr/bin/env python
"""U_obs with the sp_score-filtered ("quality-aligned") intergenicAR as the neutral reference.

Stand-alone companion to ``ud constraint`` and notebooks 02 and 05. It changes none of them and
overwrites none of their tables. The calculation is the one the main pipeline does, with one
difference: the neutral rate matrix comes from the quality-aligned intergenicAR fit

    intergenicAR/quality_aligned_chrm<chr>/sm_output/trinucleotide_lh_window<W>_qualitythreshold<T>.pickle

(written by ``ud quality fit-spscore``) and not from ``intergenicAR/chrm<chr>/sm_output/trinucleotide_lh.pickle``.

Steps, trinucleotide model, chromosomes 1-22 and X:

1. As ``ud constraint`` (``estimating_ud.stages.constraint.compute``): for every class and
   chromosome, the expected number of substitutions (ENS) on the Human edge under the class's own
   rate matrix (``selfQ`` 1) and under the neutral intergenicAR matrix with the class's own motif
   frequencies (``selfQ`` 0); ``constraint = (ENS_selfQ0 - ENS_selfQ1) / ENS_selfQ0``.
2. As notebook 02: mean and SEM of the constraint over chromosomes, per class.
3. As notebook 05: ``Udregion = (mean constraint x UT)`` clipped at zero, and its share of the sum
   over classes. ``UT``, the class lengths and the mutation rates are read, unchanged, from the
   tables notebook 04 wrote; they do not depend on the neutral reference.

Outputs, in ``--out`` (default: the tables folder), ``<tag>`` being
``qualityneutral_window<W>_qualitythreshold<T>`` (or ``mainneutral`` with ``--neutral main``):

    trinuc_ENS_<tag>.csv                   as trinuc_ENS.csv (not written with --from-constraint)
    trinuc_constraint_<tag>.csv            as trinuc_constraint.csv (not written with --from-constraint)
    trinuc_constraint_mean_sem_<tag>.csv   as trinuc_constraint_mean_sem.csv
    Uobs_<tag>.csv                         notebook 05's ``alldata_df``; total U_d is the sum of ``Udregion``

``--neutral main`` uses the standard intergenicAR fit and must reproduce ``trinuc_ENS.csv``,
``trinuc_constraint.csv`` and notebook 05's numbers: it exists to validate this script.
``--from-constraint FILE`` skips step 1 and starts from an existing constraint table, which needs
neither the fit files nor cogent3.

Run inside Udenv, in a SLURM job (step 1 loads every fit pickle):

    python scripts/uobs_quality_aligned.py --out <folder>
"""

from __future__ import annotations

import argparse
import pickle
from pathlib import Path

import pandas as pd

SUBMODEL = "trinuc"
MOTIF_LENGTH = 3
# class order of the notebook figures (notebook 02, cell 3)
REGION_ORDER = ["cds", "introns", "intronsAR", "utr3", "utr5", "proximal5IG", "proximal3IG", "distalIG"]
ENS_COLUMNS = ["Region", "Chromosome", "selfQ", "ENS", "aln_length"]
CONSTRAINT_COLUMNS = ["Region", "Chromosome", "Constraint"]


def output_tag(neutral: str, window: int, threshold: float) -> str:
    if neutral == "main":
        return "mainneutral"
    return f"qualityneutral_window{window}_qualitythreshold{threshold}"


def output_paths(out_dir: Path, tag: str, from_constraint: bool) -> dict[str, Path]:
    out_dir = Path(out_dir)
    paths = {
        "ens": out_dir / f"trinuc_ENS_{tag}.csv",
        "constraint": out_dir / f"trinuc_constraint_{tag}.csv",
        "mean_sem": out_dir / f"trinuc_constraint_mean_sem_{tag}.csv",
        "uobs": out_dir / f"Uobs_{tag}.csv",
    }
    if from_constraint:
        del paths["ens"], paths["constraint"]
    return paths


def ens_and_constraint(data_root, neutral: str, window: int, threshold: float, chromosomes=None, regions=None):
    """Step 1. Return (ENS table, constraint table), laid out like ``ud constraint`` writes them.

    ``neutral`` is ``"spscore"`` (quality-aligned intergenicAR fit) or ``"main"`` (standard fit).
    Everything else, including the stop-codon padding for cds, is ``stages.constraint``'s own code.
    """
    from cogent3.maths.matrix_exponential_integration import expected_number_subs

    from estimating_ud.regions import CHROMOSOMES_NO_Y, CONSTRAINT_REGIONS, NEUTRAL_REGION
    from estimating_ud.stages import constraint as stage
    from estimating_ud.stages.quality import quality_pickle

    if neutral not in ("spscore", "main"):
        msg = f"neutral must be 'spscore' or 'main', not {neutral!r}"
        raise ValueError(msg)
    chromosomes = tuple(chromosomes or CHROMOSOMES_NO_Y)
    regions = tuple(regions or CONSTRAINT_REGIONS)
    alphabet = stage.trinuc_alphabet()
    rows_ens, rows_constraint = [], []
    for chrm in chromosomes:
        if neutral == "spscore":
            with open(quality_pickle(data_root, NEUTRAL_REGION, chrm, window, threshold), "rb") as infile:
                igar = pickle.load(infile)
            # no _alnstat.txt exists for the quality fasta: same source as `ud quality ens-spscore`
            igar_length = len(igar.alignment)
        else:
            igar = stage.load_fit(data_root, NEUTRAL_REGION, chrm, SUBMODEL)
            igar_length = stage.get_aln_length(data_root, NEUTRAL_REGION, chrm, SUBMODEL)
        mprobs_igar, Q_igar = stage.human_edge(igar)
        del igar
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
            aln_length = stage.get_aln_length(data_root, region, chrm, SUBMODEL)
            ENS, ENS_neutral = stage.region_ens(
                stage.load_fit(data_root, region, chrm, SUBMODEL), region, SUBMODEL, Q_igar, alphabet
            )
            rows_ens.append({"Region": region, "Chromosome": chrm, "selfQ": 1, "ENS": ENS, "aln_length": aln_length})
            rows_ens.append({"Region": region, "Chromosome": chrm, "selfQ": 0, "ENS": ENS_neutral, "aln_length": aln_length})
            rows_constraint.append(
                {"Region": region, "Chromosome": chrm, "Constraint": stage.calculate_constraint(ENS, ENS_neutral)}
            )
        print(f"chromosome {chrm}: done", flush=True)
    ens = pd.DataFrame(rows_ens, columns=ENS_COLUMNS)
    constraint = pd.DataFrame(rows_constraint, columns=CONSTRAINT_COLUMNS)
    return ens, constraint


def constraint_mean_sem(constraint: pd.DataFrame) -> pd.Series:
    """Step 2. Mean and SEM over chromosomes per class, in the layout notebook 02 writes."""
    return constraint.groupby(["Region"])["Constraint"].agg(["mean", "sem"]).unstack()


def read_mean_rows(path: Path, value_name: str) -> pd.DataFrame:
    """The ``mean`` rows of a ``*_mean_sem.csv`` table, as notebook 05 reads them."""
    table = pd.read_csv(path)
    table = table[table.iloc[:, 0] == "mean"].reset_index(drop=True)
    table = table.iloc[:, 1:3].copy()
    table.columns = ["Region", value_name]
    return table


def uobs_table(mean_sem_csv: Path, tables_in: Path) -> pd.DataFrame:
    """Step 3. Notebook 05's ``alldata_df`` from a constraint mean/SEM table and notebook 04's tables."""
    tables_in = Path(tables_in)
    constraint = read_mean_rows(mean_sem_csv, "Constraint")
    numb_sites = pd.read_csv(tables_in / "length_perregion.csv").iloc[:, 1:4].copy()
    UT = pd.read_csv(tables_in / f"UT_perregion_motiflength{MOTIF_LENGTH}.csv").iloc[:, 1:4].copy()
    mut_rates = read_mean_rows(tables_in / f"average_mutrates_motiflength{MOTIF_LENGTH}_mean_sem.csv", "Mut_rates")

    alldata = constraint.merge(numb_sites, on="Region").merge(UT, on="Region").merge(mut_rates, on="Region")
    lost = sorted(set(constraint["Region"]) - set(alldata["Region"]))
    if lost:
        msg = f"classes with a constraint but no length, UT or mutation-rate row in {tables_in}: {', '.join(lost)}"
        raise ValueError(msg)

    alldata["Udregion"] = (alldata["Constraint"] * alldata["UT"]).clip(lower=0)
    alldata["Udregion_fraction"] = (alldata["Udregion"] / alldata["Udregion"].sum()).clip(lower=0)

    present = list(alldata["Region"])
    order = [r for r in REGION_ORDER if r in present] + [r for r in present if r not in REGION_ORDER]
    return alldata.set_index("Region").loc[order].reset_index()


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--neutral", choices=("spscore", "main"), default="spscore",
                        help="neutral intergenicAR fit: quality-aligned (default) or the standard one (validation)")
    parser.add_argument("--window", type=int, default=None, help="sp_score window of the quality fit (default: regions.QUALITY_WINDOW)")
    parser.add_argument("--threshold", type=float, default=None, help="sp_score threshold of the quality fit (default: regions.QUALITY_THRESHOLD)")
    parser.add_argument("--data-root", default=None, help="alignment download root (default: DATA_HUMCHIMPORANGOR114)")
    parser.add_argument("--tables", default=None, help="folder holding notebook 04's tables (default: results/tables)")
    parser.add_argument("--out", default=None, help="folder for the new tables (default: the --tables folder)")
    parser.add_argument("--from-constraint", default=None, metavar="FILE",
                        help="skip step 1 and start from this constraint table (Region, Chromosome, Constraint)")
    parser.add_argument("--overwrite", action="store_true", help="replace output tables that already exist")
    return parser.parse_args(argv)


def main(argv=None) -> dict[str, Path]:
    args = parse_args(argv)

    window, threshold = args.window, args.threshold
    if args.neutral == "spscore" and (window is None or threshold is None):
        from estimating_ud.regions import QUALITY_THRESHOLD, QUALITY_WINDOW

        window = QUALITY_WINDOW if window is None else window
        threshold = QUALITY_THRESHOLD if threshold is None else threshold

    if args.tables:
        tables_in = Path(args.tables).expanduser()
    else:
        from estimating_ud.config import results_dir

        tables_in = results_dir("tables")
    out_dir = Path(args.out).expanduser() if args.out else tables_in

    paths = output_paths(out_dir, output_tag(args.neutral, window, threshold), bool(args.from_constraint))
    existing = [str(p) for p in paths.values() if p.exists()]
    if existing and not args.overwrite:
        msg = "refusing to replace existing tables (pass --overwrite): " + ", ".join(existing)
        raise FileExistsError(msg)
    out_dir.mkdir(parents=True, exist_ok=True)

    if args.from_constraint:
        constraint = pd.read_csv(args.from_constraint, dtype={"Chromosome": str})
    else:
        from estimating_ud.config import data_root

        ens, constraint = ens_and_constraint(data_root(args.data_root), args.neutral, window, threshold)
        ens.to_csv(paths["ens"], index=False)
        constraint.to_csv(paths["constraint"], index=False)

    constraint_mean_sem(constraint).to_csv(paths["mean_sem"])
    # read the means back from the file, as notebook 05 does
    uobs = uobs_table(paths["mean_sem"], tables_in)
    uobs.to_csv(paths["uobs"], index=False)

    for path in paths.values():
        print(path)
    with pd.option_context("display.width", 200, "display.max_columns", None):
        print(uobs[["Region", "Constraint", "UT", "Udregion", "Udregion_fraction"]].to_string(index=False))
    print(f"neutral reference: {args.neutral}" + (f" (window {window}, threshold {threshold})" if args.neutral == "spscore" else ""))
    print(f"total U_d (sum of Udregion): {float(uobs['Udregion'].sum())!r}")
    return paths


if __name__ == "__main__":
    main()
