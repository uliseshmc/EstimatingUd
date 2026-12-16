#!/bin/bash
#SBATCH --job-name=trial_rnamask
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
#SBATCH --array=22
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=16gb
#SBATCH --time=05:00:00
#SBATCH --account=masel
#SBATCH --partition=standard
# Trial of the extraction calls of 2026-12-14 (docs/todo.md, "RNA genes masked in the three intergenic regions"),
# chromosome 22 only, before any raw folder is replaced. Runs the calls of proximal5IG.sh, introns.sh and
# intergenicAR.sh as they are now: RNA_allAR_1column.txt, exons_RNA_allAR_1column.txt, and
# --mask_shadow focalAR_1column.txt --strict_masking; every species masked from its own annotation.
# Writes to $DATA_HUMCHIMPORANGOR114/trial_allspecies/<region>/alldata_chrm22, never to the region folders,
# and never deletes: a trial folder that already exists stops the job.
# Submit from the repo root with scripts/submit.sh. The earlier extractions of chromosome 22 took 12 minutes
# (proximal5IG), 1 h 30 min (introns) and 52 minutes (intergenicAR), 7.1 GB at the peak.
# The first version of this script (job 25046809, cancelled) ran the --mask_ref calls into trial_RNAmask/.
source "$SLURM_SUBMIT_DIR/scripts/download/_env.sh"

[ "$CHRM" = 22 ] || { echo "the trial is for chromosome 22 only (got $CHRM)" >&2; exit 1; }
TRIAL="$DATA/trial_allspecies"

extract() {  # extract <region> <ref_coords table> <mask options of the region's wrapper...>
    local region=$1 coords=$2
    shift 2
    local out="$TRIAL/$region/alldata_chrm${CHRM}"
    if [ -e "$out" ]; then
        echo "$out already exists; the trial does not overwrite. Remove it by hand to run again." >&2
        exit 1
    fi
    mkdir -p "$TRIAL/$region"
    echo "$(date '+%F %T') $region: $*"
    eti alignments -i "$DATA/install" -od "$out" --align_name "10_primates.epo" --ref human \
        "$@" --ref_coords "$coords"
    mask_report "$out"
}

for list in RNA_allAR_1column.txt exons_RNA_allAR_1column.txt focalAR_1column.txt; do
    [ -f "$DATA/$list" ] || { echo "missing list $DATA/$list" >&2; exit 1; }
done

extract proximal5IG "$DATA/intergenic_coordinates/chrom${CHRM}_proximal5_IG_coordinates.tsv" \
    --mask "$DATA/RNA_allAR_1column.txt"
extract introns "$DATA/genic_coordinates/chrom${CHRM}_genes_merged.tsv" \
    --mask "$DATA/exons_RNA_allAR_1column.txt"
extract intergenicAR "$DATA/intergenic_coordinates/chrom${CHRM}_intergenic.tsv" \
    --mask_shadow "$DATA/focalAR_1column.txt" --strict_masking
echo "$(date '+%F %T') trial done"
