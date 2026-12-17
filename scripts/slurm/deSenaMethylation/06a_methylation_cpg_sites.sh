#!/bin/bash
#SBATCH --job-name=methylation_cpg_sites
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=8gb
#SBATCH --time=0:30:00
#SBATCH --account=masel
#SBATCH --partition=standard
# Every CpG site of chromosomes 1-22, X and Y in one table per group of samples: all 20 (ab), the ten of
# time point a and the ten of time point b. Needs the site tables of the 24 chromosomes first:
#     WINDOWS="1" CPG_WINDOWS_ONLY=1 scripts/submit.sh scripts/slurm/deSenaMethylation/06_methylation_windows.sh --mem=24G
# Submit from the repo root with scripts/submit.sh. Not an array job.
#
#     scripts/submit.sh scripts/slurm/deSenaMethylation/06a_methylation_cpg_sites.sh
#         $DATA_HUMCHIMPORANGOR114/methylation_coordinates/intermediate_files/methylation_CpGsites_{ab,a,b}_CHM13.csv
#
# The three tables took 6 minutes and 4.0 GB (job 25061596, 2026-12-15, which had asked for 4 GB).
# 06b_methylation_liftover.sh lifts the three to GRCh38.
set -euo pipefail
export SLURM_ARRAY_TASK_ID=1   # satisfies _env.sh; the chromosome it picks is unused here
source "$SLURM_SUBMIT_DIR/scripts/slurm/_env.sh"
ud methylation-cpg-sites
