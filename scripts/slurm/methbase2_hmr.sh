#!/bin/bash
#SBATCH --job-name=methbase2_hmr
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=4gb
#SBATCH --time=2:00:00
#SBATCH --account=masel
#SBATCH --partition=standard
# The hypomethylated regions (HMRs) of the human sperm methylomes of MethBase2 on hg38, read through
# the UCSC REST API by scripts/methylation/methbase2_hmr.py (its docstring has the rules) and written
# under $DATA_HUMCHIMPORANGOR114/annotations_coordinates/methylation_coordinates_UCSC/. One job, not an array, one request at
# a time. Submit from the repo root with scripts/submit.sh and a STEP in front:
#
#     STEP=trial  scripts/submit.sh scripts/slurm/methbase2_hmr.sh --time=0:30:00
#         the tests, then the track list, two tracks and one chromosome asked again, into
#         methylation_coordinates_UCSC/methbase2_hg38_trial/
#     STEP=full   scripts/submit.sh scripts/slurm/methbase2_hmr.sh
#         the track list and every selected track, into methylation_coordinates_UCSC/methbase2_hg38/
#         (about 161 requests 5 s apart). Submitted again after a job that died, it goes on: the
#         selection is kept and the files already written are skipped once their checksum is verified.
#     STEP=verify scripts/submit.sh scripts/slurm/methbase2_hmr.sh --time=0:30:00
#         no network: manifest/summary.tsv and manifest/checks.txt of methbase2_hg38/
#     STEP=union  scripts/submit.sh scripts/slurm/methbase2_hmr.sh --time=0:30:00
#         no network: the union of the regions of every file of methbase2_hg38/, as
#         methylation_coordinates_UCSC/allsamples_union.hmr.bed (chromosome, start, end; no header).
#         The three columns of all files are sorted by chromosome and start and given to
#         `bedtools merge` (the bedtools of Udenv), which joins regions that overlap or touch. The
#         chromosomes are in text order (chr1, chr10, ..., chr2, ...), not the order of the files.
#
# METHBASE2_ARGS="..." in front adds options to every call of the script (for example
# METHBASE2_ARGS="--max-items-output 0"). Nothing is overwritten or deleted by any step.
set -euo pipefail
export SLURM_ARRAY_TASK_ID=1   # satisfies _env.sh; the chromosome it picks is unused here
source "$SLURM_SUBMIT_DIR/scripts/slurm/_env.sh"
export LC_ALL=C

STEP="${STEP:?put STEP=trial, STEP=full, STEP=verify or STEP=union in front of scripts/submit.sh}"
ROOT="$DATA_HUMCHIMPORANGOR114/annotations_coordinates/methylation_coordinates_UCSC"
SCRIPT=scripts/methylation/methbase2_hmr.py
read -r -a EXTRA_ARGS <<< "${METHBASE2_ARGS:-}"

run() {
    python -u "$SCRIPT" "$@" ${EXTRA_ARGS[@]+"${EXTRA_ARGS[@]}"}
}

# The track list is asked for once per folder: list refuses to replace a selection.
list_once() {
    if [ -e "$1/manifest/selection.tsv" ]; then
        echo "$1/manifest/selection.tsv exists: the track list is not asked for again"
    else
        run list --out "$1"
    fi
}

echo "$(date '+%F %T') step=$STEP root=$ROOT"
case "$STEP" in
    trial)
        OUT="$ROOT/methbase2_hg38_trial"
        python -m pytest tests/test_methbase2_hmr.py -q
        list_once "$OUT"
        first=$(awk -F'\t' 'NR > 1 && $2 == "SRP332277" { print $1; exit }' "$OUT/manifest/selection.tsv")
        [ -n "$first" ] || { echo "no SRP332277 track in the selection" >&2; exit 1; }
        run fetch --out "$OUT" --tracks ERP110208_ERX2735840_HMR "$first"
        run check-chrom --out "$OUT" --track ERP110208_ERX2735840_HMR --chrom chr22
        echo "--- files"
        ls -lR "$OUT"
        echo "--- requests"
        cat "$OUT/logs/requests.tsv"
        ;;
    full)
        OUT="$ROOT/methbase2_hg38"
        list_once "$OUT"
        run fetch --out "$OUT"
        ;;
    verify)
        run summarize --out "$ROOT/methbase2_hg38"
        ;;
    union)
        OUT="$ROOT/methbase2_hg38"
        UNION="$ROOT/allsamples_union.hmr.bed"
        if [ -e "$UNION" ] || [ -e "$UNION.part" ]; then
            echo "$UNION or $UNION.part exists: nothing is overwritten" >&2
            exit 1
        fi
        files=("$OUT"/hmr/*/*.hmr.bed.gz)
        selected=$(($(wc -l < "$OUT/manifest/selection.tsv") - 1))
        if [ "${#files[@]}" -ne "$selected" ]; then
            echo "${#files[@]} files under $OUT/hmr and $selected tracks in the selection" >&2
            exit 1
        fi
        echo "${#files[@]} files; $(bedtools --version)"
        zcat "${files[@]}" | cut -f1-3 | sort -S 1G -k1,1 -k2,2n | bedtools merge -i stdin > "$UNION.part"
        mv -n "$UNION.part" "$UNION"
        zcat "${files[@]}" | awk '{ bases += $3 - $2 } END { printf "all files: %d regions, %.0f bases\n", NR, bases }'
        awk '{ bases += $3 - $2 } END { printf "union: %d regions, %.0f bases\n", NR, bases }' "$UNION"
        echo "wrote $UNION"
        ;;
    *)
        echo "unknown STEP '$STEP': trial, full, verify or union" >&2
        exit 1
        ;;
esac
echo "$(date '+%F %T') step=$STEP done"
