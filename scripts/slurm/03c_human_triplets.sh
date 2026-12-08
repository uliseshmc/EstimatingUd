#!/bin/bash
#SBATCH --job-name=human_triplets
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
#SBATCH --array=1-23
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=10gb
#SBATCH --time=00:30:00
#SBATCH --account=masel
#SBATCH --partition=standard
# Submit from the repo root with scripts/submit.sh (it creates logs/ first).
# Trinucleotide counts of every region on the Human genome: $DATA/human_triplets/chrm<chr>.csv.
# Reads only $DATA/install and the three *_1column.txt repeat lists; needs no raw fragments.
# Chromosomes 1-22 and X (Y is not used downstream). Chromosome 1 takes about a minute and 5 GB.

source "$SLURM_SUBMIT_DIR/scripts/slurm/_env.sh"

ud human-triplets --chrm "$CHROMOSOME"
