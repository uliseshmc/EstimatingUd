#!/bin/bash
#SBATCH --job-name=methylation_windows
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
#SBATCH --array=1-24
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=8gb
#SBATCH --time=01:00:00
#SBATCH --account=masel
#SBATCH --partition=standard
# Submit from the repo root with scripts/submit.sh (it creates logs/ first).
# Sperm CpG methylation per genomic window, one chromosome per task (1-22, X, Y), from
# $DATA/methylation_coordinates/GSE222340_RAW.tar: $DATA/methylation_coordinates/intermediate_files/bychromosome/chrm<chr>_window<W>_{persample,mean,samples}.csv
# (docs/deSenaMethylation/methylation_data.md). Every task reads the 20 sample files to their end once, whatever the
# number of window sizes. Other sizes:  WINDOWS="10000 2000" scripts/submit.sh scripts/slurm/deSenaMethylation/06_methylation_windows.sh
# Chromosome 22 with the four default sizes took 6 minutes and 1.2 GB (2026-12-09); chromosome 1 has 3.7 times its CpGs.
# 0.1 kb windows need more than the 8 GB asked for here, 16.9 GB on chromosome 2 (2026-12-11):
#   WINDOWS="100" scripts/submit.sh scripts/slurm/deSenaMethylation/06_methylation_windows.sh --mem=32G
# The individual CpG sites are windows of 1 that list a CpG, without a per-sample table (--cpg-windows-only);
# there the value of a group is the mean of its samples that have reads (18.1 GB at most on 2026-12-11):
#   WINDOWS="1" CPG_WINDOWS_ONLY=1 scripts/submit.sh scripts/slurm/deSenaMethylation/06_methylation_windows.sh --mem=24G
# then 06a_methylation_cpg_sites.sh and 06b_methylation_liftover.sh.

source "$SLURM_SUBMIT_DIR/scripts/slurm/_env.sh"

WINDOW_ARGS=()
for window in ${WINDOWS:-100000 10000 5000 1000}; do
    WINDOW_ARGS+=(--window "$window")
done

if [ -n "${CPG_WINDOWS_ONLY:-}" ]; then
    WINDOW_ARGS+=(--cpg-windows-only)
fi

ud methylation-windows --chrm "$CHROMOSOME" "${WINDOW_ARGS[@]}"
