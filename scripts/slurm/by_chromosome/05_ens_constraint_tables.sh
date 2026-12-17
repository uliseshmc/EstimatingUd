#!/bin/bash
#SBATCH --job-name=ens_constraint_tables
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=40gb
#SBATCH --time=4:00:00
#SBATCH --account=masel
#SBATCH --partition=standard
# Stage 5: the ENS and constraint tables of every region, chromosomes 1-22 + X, and the mean/SEM
# table of the constraint (chromosomes 1-22, a negative constraint counted as 0).
# Submit from the repo root with scripts/submit.sh. Not an array job: one run loads every fit.
#
#     scripts/submit.sh scripts/slurm/by_chromosome/05_ens_constraint_tables.sh
#         both submodels against the stage 4 intergenicAR fit, every non-cds region filtered with the
#         gap flank of stage 3 (6 columns, or GAP_FLANK=<columns> in front of scripts/submit.sh):
#         results/tables/by_chromosome/{singlent,trinuc}_{ENS,constraint,constraint_mean_sem}_gapflank_6bpomitted.csv
#     NEUTRAL=quality scripts/submit.sh scripts/slurm/by_chromosome/05_ens_constraint_tables.sh
#         no longer used (2026-12-15): trinuc against the sp_score-filtered intergenicAR fit, which did
#         not go through the gap-flank filter the other regions went through. It writes
#         results/tables/by_chromosome/trinuc_{ENS,constraint,constraint_mean_sem}_qualityneutral_window60_qualitythreshold0.5_gapflank_6bpomitted.csv
set -euo pipefail
export SLURM_ARRAY_TASK_ID=1   # satisfies _env.sh; the chromosome it picks is unused here
source "$SLURM_SUBMIT_DIR/scripts/slurm/_env.sh"
ud constraint --neutral "${NEUTRAL:-main}" ${GAP_FLANK_ARGS[@]+"${GAP_FLANK_ARGS[@]}"}
