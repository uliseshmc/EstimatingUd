#!/bin/bash
#SBATCH --job-name=intergenic_RNA
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
#SBATCH --array=1-24
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=16gb
#SBATCH --time=12:00:00
#SBATCH --account=masel
#SBATCH --partition=standard
# Submit from the repo root with scripts/submit.sh. Needs $DATA_HUMCHIMPORANGOR114/install
# (eti install) and $DATA_HUMCHIMPORANGOR114/rna_coordinates/ written by `ud rna-coords`.
# Intergenic RNA: all transcripts, introns and exons, of the RNA genes (rRNA snRNA scaRNA snoRNA ribozyme
# miRNA vault_RNA misc_RNA lncRNA sRNA) outside the protein-coding gene spans, without the exons of
# pseudogenes, TEC and IG/TR genes (rules in estimating_ud.rna_coords), all repeats masked. No --mask_ref:
# each species is masked from its own repeat annotation, as for utr5 and utr3.
# Not yet a region of the pipeline (regions.REGIONS): nothing filters or fits these fragments.
# Measured on 2026-12-14 and 15 (jobs 25047873 and 25049221): about 15 Mb of table per hour, the longest
# task 4 h 42 min (chromosome 2, 69.8 Mb), 9.6 GB at the peak (chromosome 1). --mem=16gb makes Puma
# allocate 4 CPUs and 20 GB to a task.
# About 55% of the Human bases are masked (chromosomes 1-22: 55.0% counted over every fragment). The mask
# report below prints 35% to 50% for that, because it divides the masked bases by the other characters of
# the Human rows, gaps included (docs/by_chromosome/pipeline_downloaddata.md). A figure near 0% means the masking failed.
# The rows are long, so most fragments hold a repeat: the report is called without "short".
# A raw folder that already holds fragments is refused; submit with REPLACE_EXISTING=1 to have eti delete it first.

source "$SLURM_SUBMIT_DIR/scripts/download/_env.sh"

OUT="$DATA/intergenic_RNA/alldata_chrm${CHRM}"
TABLE="$DATA/rna_coordinates/chrom${CHRM}_intergenic_RNA.tsv"
if [ ! -f "$TABLE" ]; then
    echo "missing $TABLE; write it with: ud rna-coords" >&2
    exit 1
fi
if [ "$(wc -l < "$TABLE")" -lt 2 ]; then
    echo "$TABLE holds no row besides its header; nothing to extract" >&2
    exit 1
fi
prepare_outdir "$OUT"
eti alignments -i "$DATA/install" -od "$OUT" --align_name "10_primates.epo" --ref human \
    --mask "$DATA/allAR_1column.txt" --ref_coords "$TABLE" \
    ${ETI_FORCE[@]+"${ETI_FORCE[@]}"}
mask_report "$OUT"
