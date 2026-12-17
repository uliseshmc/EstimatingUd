#!/bin/bash
#SBATCH --job-name=proximal3IG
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
# (eti install) and $DATA_HUMCHIMPORANGOR114/intergenic_coordinates/ written by `ud intergenic-coords`.
# Intergenic sequence within 3 kb downstream of a protein-coding gene (rules in estimating_ud.intergenic_coords), RNA genes and repeats masked.
# Since 2026-12 the list is RNA_allAR_1column.txt: the RNA gene biotypes (rRNA snRNA scaRNA snoRNA ribozyme
# miRNA vault_RNA misc_RNA lncRNA sRNA, and lincRNA and Y_RNA, the names the chimpanzee and orangutan
# annotations use), each masked as the whole gene, then the lines of allAR_1column.txt. Every species is
# masked from its own annotation, as in every other region.
# A folder extracted with allAR_1column.txt must be replaced, not added to (docs/todo.md).
# A raw folder that already holds fragments is refused; submit with REPLACE_EXISTING=1 to have eti delete it first.

source "$SLURM_SUBMIT_DIR/scripts/download/_env.sh"

OUT="$DATA/proximal3IG/alldata_chrm${CHRM}"
prepare_outdir "$OUT"
eti alignments -i "$DATA/install" -od "$OUT" --align_name "10_primates.epo" --ref human \
    --mask "$DATA/RNA_allAR_1column.txt" --ref_coords "$DATA/intergenic_coordinates/chrom${CHRM}_proximal3_IG_coordinates.tsv" \
    ${ETI_FORCE[@]+"${ETI_FORCE[@]}"}
mask_report "$OUT"
