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
# Limit it to some regions with REGIONS="utr5 utr3 introns" scripts/submit.sh scripts/slurm/by_chromosome/04_fit.sh
# The non-cds regions are fitted on the alignments of the gap flank of stage 3 (6 columns, or GAP_FLANK=<columns>
# in front of scripts/submit.sh) and their pickles carry its label; cds has none. The cds fits do not depend on
# the flank: to fit the non-cds regions alone,
#     REGIONS="intronsAR utr3 utr5 introns intergenicAR distalIG proximal5IG proximal3IG intergenic_RNA" scripts/submit.sh scripts/slurm/by_chromosome/04_fit.sh --array=1-23
# Without REGIONS every region of regions.REGIONS is fitted, intergenic_RNA included (since 2026-12-16): a region
# that stage 3 has not filtered for the chromosome stops the task with FileNotFoundError.

source "$SLURM_SUBMIT_DIR/scripts/slurm/_env.sh"

ud fit --chrm "$CHROMOSOME" --submodel singlent ${REGION_ARGS[@]+"${REGION_ARGS[@]}"} ${GAP_FLANK_ARGS[@]+"${GAP_FLANK_ARGS[@]}"}
ud fit --chrm "$CHROMOSOME" --submodel trinuc ${REGION_ARGS[@]+"${REGION_ARGS[@]}"} ${GAP_FLANK_ARGS[@]+"${GAP_FLANK_ARGS[@]}"}
