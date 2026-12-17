#!/bin/bash
#SBATCH --job-name=filter_noncds
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
#SBATCH --array=1-24
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=8gb
#SBATCH --time=8:00:00
#SBATCH --account=masel
#SBATCH --partition=standard
# Submit from the repo root with scripts/submit.sh (it creates logs/ first).
# Stage 3 now also filters utr5, utr3 and introns (the former stage 2), hence the longer limit.
# Limit it to some regions with REGIONS="utr5 utr3 introns" scripts/submit.sh scripts/slurm/by_chromosome/03_filter_noncds.sh
# Nothing is kept within 6 columns of a gap; another flank with GAP_FLANK=<columns> in front of scripts/submit.sh.
# Writes <label>_gapflank_<x>bpomitted.fa, its _alnstat and its _stretches table per region.

source "$SLURM_SUBMIT_DIR/scripts/slurm/_env.sh"

ud filter-noncds --chrm "$CHROMOSOME" --submodel singlent ${REGION_ARGS[@]+"${REGION_ARGS[@]}"} ${GAP_FLANK_ARGS[@]+"${GAP_FLANK_ARGS[@]}"}
ud filter-noncds --chrm "$CHROMOSOME" --submodel trinuc ${REGION_ARGS[@]+"${REGION_ARGS[@]}"} ${GAP_FLANK_ARGS[@]+"${GAP_FLANK_ARGS[@]}"}
