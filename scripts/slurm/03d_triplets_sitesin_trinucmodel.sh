#!/bin/bash
#SBATCH --job-name=triplets_sitesin_trinucmodel
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
#SBATCH --array=1-22
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=8gb
#SBATCH --time=02:00:00
#SBATCH --account=masel
#SBATCH --partition=standard
# Submit from the repo root with scripts/submit.sh (it creates logs/ first).
# Trinucleotide counts on the blocks of the filtered alignments, the eight regions with a constraint:
# $DATA/human_triplets_sitesin_trinucmodel/chrm<chr>.csv (docs/human_seqtodo_plan.md, chunk 6).
# Reads the raw fragments of <region>/alldata_chrm<chr>/, the trinucleotide_filtered.fa files of
# stages 1 and 3 and $DATA/install. Every cds gene is aligned again, as in stage 1.
# Chromosomes 1-22 only: X (task 23) is not part of U_T. Chromosome 21 takes under a minute and 1 GB.

source "$SLURM_SUBMIT_DIR/scripts/slurm/_env.sh"

ud triplets-sitesin-trinucmodel --chrm "$CHROMOSOME"
