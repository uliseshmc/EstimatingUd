#!/bin/bash
# The part of every genomic region that lies in a hypomethylated region (HMR) of at least one of the
# 161 sperm methylomes of MethBase2: `bedtools intersect` of each file of `ud regions-bed` with
# allsamples_union.hmr.bed (docs/methylation_sources.md). No network, no job: seconds, run from the
# repo root in the Udenv environment:
#
#     scripts/methylation/regions_hmr_intersect.sh
#
# Reads, under $DATA_HUMCHIMPORANGOR114/annotations_coordinates/:
#     genomic_regions/<region>.bed                          the eleven regions (22, not chr22)
#     methylation_coordinates_UCSC/allsamples_union.hmr.bed the union of the HMRs (chr22)
# Writes, under genomic_regions_and_methylation/ (OUT=<folder> in front gives another):
#     <region>_allsamples_union_hmr.bed                     chromosome, start, stop; no header
#     genomic_regions_allsamples_union_hmr_summary.tsv      rows and bases per region
#
# The two inputs are on the same assembly (GRCh38 is hg38) and both are 0-based [start, stop), so only
# the chromosome names differ: `chr` is taken off the union, and chrM, which no region file holds, is
# left out. A row of a region that reaches outside an HMR is cut at the HMR's edge, so every row of
# the output lies in one row of the region file and in one HMR. Neither input has two rows that
# overlap, so no base is written twice. The rows are sorted as the region files are (chromosomes as
# text, then start).
#
# Nothing is written unless, for every region, the bases are the same with the two files given to
# bedtools the other way round, and the eleven outputs together with the bases of the union that are
# in no region (stretches of N) are the union. Nothing is overwritten.
set -euo pipefail
export LC_ALL=C

DATA="${DATA_HUMCHIMPORANGOR114:?set DATA_HUMCHIMPORANGOR114 to the data root}"
ROOT="$DATA/annotations_coordinates"
REGIONS_DIR="$ROOT/genomic_regions"
UNION="$ROOT/methylation_coordinates_UCSC/allsamples_union.hmr.bed"
OUT="${OUT:-$ROOT/genomic_regions_and_methylation}"
LABEL=allsamples_union_hmr
SUMMARY="$OUT/genomic_regions_${LABEL}_summary.tsv"
REGIONS=(cds utr5 utr3 introns intronsAR proximal5IG proximal3IG distalIG intergenic_RNA intergenicAR other)

bases() { awk '{ n += $3 - $2 } END { printf "%d", n }' "$@"; }
rows() { awk 'END { printf "%d", NR }' "$@"; }

[ -f "$UNION" ] || { echo "$UNION is missing" >&2; exit 1; }
for region in "${REGIONS[@]}"; do
    [ -f "$REGIONS_DIR/$region.bed" ] || { echo "$REGIONS_DIR/$region.bed is missing: run ud regions-bed" >&2; exit 1; }
    if [ -e "$OUT/${region}_$LABEL.bed" ]; then
        echo "$OUT/${region}_$LABEL.bed exists: nothing is overwritten" >&2
        exit 1
    fi
done
[ ! -e "$SUMMARY" ] || { echo "$SUMMARY exists: nothing is overwritten" >&2; exit 1; }

mkdir -p "$OUT"
TMP=$(mktemp -d "$OUT/.partial.XXXXXX")
trap 'rm -rf "$TMP"' EXIT
echo "$(bedtools --version); union: $(rows "$UNION") regions, $(bases "$UNION") bases"

# the union under the chromosome names of the region files
cut -f1 "$REGIONS_DIR"/*.bed | uniq | sort -u > "$TMP/chromosomes"
sed 's/^chr//' "$UNION" | cut -f1-3 | sort -S 1G -k1,1 -k2,2n > "$TMP/union_renamed.bed"
awk 'NR == FNR { known[$1]; next } $1 in known' "$TMP/chromosomes" "$TMP/union_renamed.bed" > "$TMP/hmr.bed"
awk 'NR == FNR { known[$1]; next } !($1 in known) { n[$1]++; b[$1] += $3 - $2 }
     END { for (c in n) printf "left out, on no chromosome of the region files: %s, %d regions, %d bases\n", c, n[c], b[c] }' \
    "$TMP/chromosomes" "$TMP/union_renamed.bed"
hmr_rows=$(rows "$TMP/hmr.bed")
hmr_bases=$(bases "$TMP/hmr.bed")
echo "union on the chromosomes of the region files: $hmr_rows regions, $hmr_bases bases"

printf 'region\tregion_rows\tregion_bases\trows_in_hmr\tbases_in_hmr\tfraction_of_region_in_hmr\tfraction_of_hmr_in_region\n' > "$TMP/summary.tsv"
all_region_rows=0; all_region_bases=0; all_rows=0; all_bases=0
for region in "${REGIONS[@]}"; do
    source="$REGIONS_DIR/$region.bed"
    result="$TMP/${region}_$LABEL.bed"
    # bedtools gives the HMRs inside one row of the region in no fixed order: sort them
    bedtools intersect -a "$source" -b "$TMP/hmr.bed" | sort -S 1G -k1,1 -k2,2n > "$result"
    found=$(bases "$result")
    reverse=$(bedtools intersect -a "$TMP/hmr.bed" -b "$source" | bases)
    if [ "$found" != "$reverse" ]; then
        echo "$region: $found bases with the region first and $reverse with the union first" >&2
        exit 1
    fi
    sort -c -k1,1 -k2,2n "$result"
    region_rows=$(rows "$source"); region_bases=$(bases "$source"); found_rows=$(rows "$result")
    awk -v OFS='\t' -v r="$region" -v rr="$region_rows" -v rb="$region_bases" -v fr="$found_rows" -v fb="$found" -v hb="$hmr_bases" \
        'BEGIN { print r, rr, rb, fr, fb, sprintf("%.6f", fb / rb), sprintf("%.6f", fb / hb) }' >> "$TMP/summary.tsv"
    all_region_rows=$((all_region_rows + region_rows)); all_region_bases=$((all_region_bases + region_bases))
    all_rows=$((all_rows + found_rows)); all_bases=$((all_bases + found))
done
awk -v OFS='\t' -v rr="$all_region_rows" -v rb="$all_region_bases" -v fr="$all_rows" -v fb="$all_bases" -v hb="$hmr_bases" \
    'BEGIN { print "all", rr, rb, fr, fb, sprintf("%.6f", fb / rb), sprintf("%.6f", fb / hb) }' >> "$TMP/summary.tsv"

# every base of the union is in one region or in none: the regions leave out only the stretches of N
for region in "${REGIONS[@]}"; do cat "$REGIONS_DIR/$region.bed"; done | sort -S 2G -k1,1 -k2,2n | bedtools merge -i stdin > "$TMP/all_regions.bed"
outside=$(bedtools subtract -a "$TMP/hmr.bed" -b "$TMP/all_regions.bed" | bases)
if [ $((all_bases + outside)) -ne "$hmr_bases" ]; then
    echo "the eleven outputs hold $all_bases bases and $outside bases of the union are in no region: not the $hmr_bases of the union" >&2
    exit 1
fi
echo "bases of the union in no region (N in the genome): $outside"

for region in "${REGIONS[@]}"; do mv -n "$TMP/${region}_$LABEL.bed" "$OUT/${region}_$LABEL.bed"; done
mv -n "$TMP/summary.tsv" "$SUMMARY"
column -t -s $'\t' "$SUMMARY"
echo "wrote $OUT"
