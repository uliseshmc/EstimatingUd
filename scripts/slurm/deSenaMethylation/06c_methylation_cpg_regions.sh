#!/bin/bash
#SBATCH --job-name=methylation_cpg_regions
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=24gb
#SBATCH --time=1:00:00
#SBATCH --account=masel
#SBATCH --partition=standard
# Every CpG of the installed GRCh38 genome (chromosomes 1-22, X, Y) with its genomic region (the eleven
# regions of triplet_coords) and the sperm methylation of one group of samples, read from
# methylation_CpGsites_<samples>_GRCh38.csv (after 06b_methylation_liftover.sh; docs/deSenaMethylation/methylation_data.md).
# Submit from the repo root with scripts/submit.sh. Not an array job: one table for all chromosomes.
#
#     scripts/submit.sh scripts/slurm/deSenaMethylation/06c_methylation_cpg_regions.sh               # time point a
#     SAMPLES=ab scripts/submit.sh scripts/slurm/deSenaMethylation/06c_methylation_cpg_regions.sh    # all 20 samples (or b)
#         $DATA_HUMCHIMPORANGOR114/methylation_coordinates/CpGs_GRCh38_regions_methylation_<samples>.csv
#         $DATA_HUMCHIMPORANGOR114/methylation_coordinates/CpGs_GRCh38_regions_methylation_<samples>_summary.csv
#
# --mem=24gb makes Slurm allocate 5 CPUs and 25 GB on Puma. The table of time point a took 5 minutes 26
# seconds and 6.7 GB (job 25068676, 2026-12-16; 29,401,360 CpGs), so the request is generous: --mem=10gb
# (2 CPUs) after the wrapper's name would do. A trial on one chromosome writes elsewhere:
# ud methylation-cpg-regions --chrm 22 --out-dir <folder> (15 seconds and 3.0 GB).
set -euo pipefail
export SLURM_ARRAY_TASK_ID=1   # satisfies _env.sh; the chromosome it picks is unused here
source "$SLURM_SUBMIT_DIR/scripts/slurm/_env.sh"
ud methylation-cpg-regions --samples "${SAMPLES:-a}"
