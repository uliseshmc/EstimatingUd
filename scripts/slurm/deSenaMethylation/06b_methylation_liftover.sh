#!/bin/bash
#SBATCH --job-name=methylation_liftover
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=24gb
#SBATCH --time=2:00:00
#SBATCH --account=masel
#SBATCH --partition=standard
# The CpG sites of methylation_CpGsites_{ab,a,b}_CHM13.csv (33.9 million, after 06a_methylation_cpg_sites.sh)
# lifted from T2T-CHM13 to GRCh38 with the liftOver program and the T2T chain file chm13v2-grch38.chain of
# $DATA_HUMCHIMPORANGOR114/methylation_coordinates/liftover_data/ (docs/deSenaMethylation/methylation_data.md). The three
# tables list the same sites, which are lifted once.
# Submit from the repo root with scripts/submit.sh. Not an array job: every site is lifted in one run,
# so that two sites landing on one GRCh38 position are found whatever their chromosomes.
#
#     scripts/submit.sh scripts/slurm/deSenaMethylation/06b_methylation_liftover.sh
#         $DATA_HUMCHIMPORANGOR114/methylation_coordinates/intermediate_files/methylation_CpGsites_{ab,a,b}_GRCh38.csv
#         $DATA_HUMCHIMPORANGOR114/methylation_coordinates/liftover_data/methylation_CpGsites_{ab,a,b}_CHM13_dropped.csv
#         $DATA_HUMCHIMPORANGOR114/methylation_coordinates/liftover_data/methylation_CpGsites_CHM13_unmapped.bed
#         results/tables/deSenaMethylation/methylation_liftover_summary.csv
#
# --mem=24gb makes Slurm allocate 5 CPUs and 25 GB on Puma. The three tables took 16 minutes and 16.1 GB
# (job 25061597, 2026-12-15, with 20 GB allocated); one table alone, 14 minutes and 10.1 GB.
set -euo pipefail
export SLURM_ARRAY_TASK_ID=1   # satisfies _env.sh; the chromosome it picks is unused here
source "$SLURM_SUBMIT_DIR/scripts/slurm/_env.sh"
ud methylation-liftover
