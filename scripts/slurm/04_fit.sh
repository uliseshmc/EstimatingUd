#!/bin/bash
#SBATCH --job-name=fit
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
#SBATCH --array=1-24
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=40gb
#SBATCH --time=8:00:00
#SBATCH --account=masel
#SBATCH --partition=standard
# Submit from the repo root with scripts/submit.sh (it creates logs/ first).
# Limit it to some regions with REGIONS="utr5 utr3 introns" scripts/submit.sh scripts/slurm/04_fit.sh

source "$SLURM_SUBMIT_DIR/scripts/slurm/_env.sh"

ud fit --chrm "$CHROMOSOME" --submodel singlent ${REGION_ARGS[@]+"${REGION_ARGS[@]}"}
ud fit --chrm "$CHROMOSOME" --submodel trinuc ${REGION_ARGS[@]+"${REGION_ARGS[@]}"}
