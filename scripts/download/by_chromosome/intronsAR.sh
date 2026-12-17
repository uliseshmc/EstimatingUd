#!/bin/bash
#SBATCH --job-name=intronsAR
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
#SBATCH --array=1-24
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=16gb
#SBATCH --time=2-00:00:00
#SBATCH --account=masel
#SBATCH --partition=standard
# Submit from the repo root with scripts/submit.sh. Needs $DATA_HUMCHIMPORANGOR114/install
# (eti install) and $DATA_HUMCHIMPORANGOR114/genic_coordinates/ written by `ud genic-coords`.
# Ancestral repeats in the merged protein-coding gene spans; the rest is masked. The spans are the
# table the introns are extracted from, so no position is requested twice. Until 2026-12 this wrapper
# extracted one fragment per gene (--coord_names), which held the positions of overlapping genes
# more than once; a folder still holding those fragments must be replaced, not added to.
# Not removed: focal repeats inside exons.
# --strict_masking (since 2026-12, ensembl_tui 0.7.10): a record with no focal repeat in its own species'
# annotation is masked whole; --mask_shadow alone left it entirely unmasked (docs/todo.md). A folder
# extracted without it must be replaced, not added to.
# A raw folder that already holds fragments is refused; submit with REPLACE_EXISTING=1 to have eti delete it first.

source "$SLURM_SUBMIT_DIR/scripts/download/_env.sh"

OUT="$DATA/intronsAR/alldata_chrm${CHRM}"
prepare_outdir "$OUT"
eti alignments -i "$DATA/install" -od "$OUT" --align_name "10_primates.epo" --ref human \
    --mask_shadow "$DATA/focalAR_1column.txt" --strict_masking --ref_coords "$DATA/genic_coordinates/chrom${CHRM}_genes_merged.tsv" \
    ${ETI_FORCE[@]+"${ETI_FORCE[@]}"}
mask_report "$OUT"
