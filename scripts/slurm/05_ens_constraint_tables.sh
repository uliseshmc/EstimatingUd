#!/bin/bash
#SBATCH --job-name=ens_constraint_tables
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=30gb
#SBATCH --time=4:00:00
#SBATCH --account=masel
#SBATCH --partition=standard
# Stage 5: the ENS and constraint tables of every region, chromosomes 1-22 + X, and the mean/SEM
# table of the constraint (chromosomes 1-22, a negative constraint counted as 0).
# Submit from the repo root with scripts/submit.sh. Not an array job: one run loads every fit.
#
#     scripts/submit.sh scripts/slurm/05_ens_constraint_tables.sh
#         both submodels against the stage 4 intergenicAR fit:
#         results/tables/{singlent,trinuc}_{ENS,constraint,constraint_mean_sem}.csv
#     NEUTRAL=quality scripts/submit.sh scripts/slurm/05_ens_constraint_tables.sh
#         trinuc against the sp_score-filtered intergenicAR fit (after q3_fit_spscore.sh):
#         results/tables/trinuc_{ENS,constraint,constraint_mean_sem}_qualityneutral_window60_qualitythreshold0.5.csv
set -euo pipefail
export SLURM_ARRAY_TASK_ID=1   # satisfies _env.sh; the chromosome it picks is unused here
source "$SLURM_SUBMIT_DIR/scripts/slurm/_env.sh"
ud constraint --neutral "${NEUTRAL:-main}"
