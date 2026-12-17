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
# Trinucleotide counts on the filtered trinucleotide alignments, the nine regions with a constraint:
# $DATA/human_triplets_sitesin_trinucmodel_gapflank_<x>bpomitted/chrm<chr>.csv (docs/by_chromosome/human_seqtodo_plan.md, chunk 6).
# Every region but cds: reads trinucleotide_filtered_gapflank_<x>bpomitted.fa, its alnstat and its
# stretches table (stage 3) and $DATA/install; the raw fragments are not opened. cds: reads the raw
# cds files and cds/chrm<chr>/trinucleotide_filtered.fa, and aligns every gene again, as in stage 1.
# The gap flank is 6; another with GAP_FLANK=<columns> in front of scripts/submit.sh (the one of wrappers 03, 04 and 05).
# Chromosomes 1-22 only: X (task 23) is not part of U_T.

source "$SLURM_SUBMIT_DIR/scripts/slurm/_env.sh"

ud triplets-sitesin-trinucmodel --chrm "$CHROMOSOME" ${GAP_FLANK_ARGS[@]+"${GAP_FLANK_ARGS[@]}"}
