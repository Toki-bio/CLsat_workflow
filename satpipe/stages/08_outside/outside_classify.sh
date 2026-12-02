#!/usr/bin/env bash
# =============================================================================
# Stage 22 outside, step b2: classes of the copies outside the catalogue.
#   kept         real clusters with rescored bits >= MIN_BITS; MIN_BITS must exceed every control cluster
#                (shuffled consensuses), otherwise the script stops
#   hapdup_array the copy overlaps a catalogue locus removed by the haplotype-duplicate rule (stage 16,
#                regions/hapdup.tsv verdict REMOVED): the removed array found again
#   array_part   gap to the nearest catalogue locus <= TAIL_MONO monomers of the copy's family (one expansion
#                window): the array continues past the catalogue end, or a domain of another subfamily joins it
#   near         gap <= NEAR_BP
#   dispersed    farther, or no catalogue locus on the contig
# Usage: outside_classify.sh <clusters_all.tsv> <removed.bed> <out.tsv>
#   removed.bed  contig start0 end locus code of the loci removed by the haplotype-duplicate rule (may be empty)
# Output: <out.tsv> = the kept rows of clusters_all.tsv (set real) with a column `class` added
# Environment: MIN_BITS [65], TAIL_MONO [3], NEAR_BP [20000]
# Tools: bedtools, gawk.
# =============================================================================
set -euo pipefail
[[ $# -eq 3 ]] || { echo "Usage: $0 <clusters_all.tsv> <removed.bed> <out.tsv>" >&2; exit 1; }
CL=$1; RM=$2; OUT=$3
MIN_BITS=${MIN_BITS:-65}; TAIL_MONO=${TAIL_MONO:-3}; NEAR_BP=${NEAR_BP:-20000}
export LC_ALL=C
ctl=$(gawk -F'\t' 'NR > 1 && $2 != "real" && $17 + 0 > m { m = $17 + 0 } END { print m + 0 }' "$CL")
gawk -v m="$ctl" -v t="$MIN_BITS" 'BEGIN { if (m >= t) { printf "outside_classify: a control cluster scores %s bits, not below MIN_BITS %s\n", m, t > "/dev/stderr"; exit 1 } }'
echo "best control cluster: $ctl bits (MIN_BITS $MIN_BITS)"
tmp=$(mktemp -d "${TMPDIR:-/tmp}/outside_classify.XXXXXX"); trap 'rm -rf -- "$tmp"' EXIT
gawk -F'\t' -v OFS='\t' -v t="$MIN_BITS" 'NR > 1 && $2 == "real" && $17 + 0 >= t { print $4, $5, $6, $1 }' "$CL" | sort -k1,1 -k2,2n > "$tmp/kept.bed"
: > "$tmp/hd.ids"
if [[ -s "$RM" ]]; then bedtools intersect -u -a "$tmp/kept.bed" -b "$RM" | cut -f4 > "$tmp/hd.ids"; fi
gawk -F'\t' -v OFS='\t' -v t="$MIN_BITS" -v tm="$TAIL_MONO" -v nb="$NEAR_BP" -v HD="$tmp/hd.ids" '
  BEGIN { while ((getline l < HD) > 0) hd[l] = 1 }
  NR == 1 { print $0, "class"; next }
  $2 == "real" && $17 + 0 >= t {
      d = $22 + 0; m = $20 + 0
      c = ($1 in hd) ? "hapdup_array" : (d >= 0 && d <= tm * m) ? "array_part" : (d >= 0 && d <= nb) ? "near" : "dispersed"
      print $0, c; n[c]++ }
  END { for (k in n) printf "%s %d\n", k, n[k] > "/dev/stderr" }' "$CL" > "$OUT"
echo "kept copies: $(( $(wc -l < "$OUT") - 1 ))"
