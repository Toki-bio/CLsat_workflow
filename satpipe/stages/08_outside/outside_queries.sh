#!/usr/bin/env bash
# =============================================================================
# Stage 22 outside: queries for the outside-copy search.
#   real     one doubled consensus per family:              <fam>x2.fa        (record <fam>_x2)
#   control  N dinucleotide-shuffled copies of each family,  shuf<k>_<fam>x2.fa (record shuf<k>_<fam>_x2)
#            doubled after shuffling (dinuc_shuffle.py, Euler-tour method, fixed seed)
# Letters other than ACGT are removed and the sequence upper-cased before doubling.
# Usage: outside_queries.sh <families.tsv> <out_dir>      families.tsv: family mono consensus_fasta
# Environment: SHUFFLES [5], SEED [20261111]
# Tools: python3, gawk.
# =============================================================================
set -euo pipefail
[[ $# -eq 2 ]] || { echo "Usage: $0 <families.tsv> <out_dir>" >&2; exit 1; }
FAM=$1; OUT=$2; SHUFFLES=${SHUFFLES:-5}; SEED=${SEED:-20261111}
HERE=$(cd "$(dirname "$0")" && pwd -P)
mkdir -p "$OUT/src"                          # src/: families.fa, shuffled.fa (inputs of the shuffle, not queries)
: > "$OUT/src/families.fa"
while IFS=$'\t' read -r fam mono fa || [[ -n "${fam:-}" ]]; do   # also a last line without a newline
    [[ -n "$fam" && "${fam:0:1}" != "#" ]] || continue
    gawk -v F="$fam" '!/^>/ { s = s $0 } END { gsub(/[^ACGTacgt]/, "", s); s = toupper(s); printf ">%s_x2\n%s%s\n", F, s, s }' \
        "$fa" > "$OUT/${fam}x2.fa"
    gawk -v F="$fam" '!/^>/ { s = s $0 } END { gsub(/[^ACGTacgt]/, "", s); printf ">%s\n%s\n", F, toupper(s) }' "$fa" >> "$OUT/src/families.fa"   # shuffled = the cleaned query
done < "$FAM"
if [[ "$SHUFFLES" -gt 0 ]]; then
    python3 "$HERE/dinuc_shuffle.py" "$OUT/src/families.fa" "$SHUFFLES" "$SEED" > "$OUT/src/shuffled.fa"
    gawk -v D="$OUT" '/^>/ { n = substr($1, 2); next }
        { s = toupper($0); gsub(/[^ACGT]/, "", s); f = D "/" n "x2.fa"; printf ">%s_x2\n%s%s\n", n, s, s > f; close(f) }' "$OUT/src/shuffled.fa"
fi
n=$(find "$OUT" -maxdepth 1 -name '*x2.fa' | wc -l)
[[ $n -gt 0 ]] || { echo "no family rows in $FAM" >&2; exit 1; }
echo "$n"
