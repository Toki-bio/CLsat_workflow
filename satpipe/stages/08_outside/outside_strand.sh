#!/usr/bin/env bash
# =============================================================================
# Stage 22 outside, step d: strand of the satellite along every catalogue locus and every outside copy, and the
# inverted (head-to-head / tail-to-tail) junctions inside them.
#
# Each interval is cut into windows of WIN bp at STEP-bp steps (a shorter interval gives one window). Every window is
# searched with each doubled family consensus (ssearch36 -n -z 3 -E 1, both strands; chunks of CHUNK windows, because
# ssearch36 lists at most ~47-50k library hits per query); the best hit by bits gives the window's family and strand
# (a minus hit reports the query coordinates reversed). Windows below WIN_BITS are dropped. Consecutive windows on one
# strand form a run; a junction is a run of >= MIN_RUN windows meeting a run of >= MIN_RUN on the other strand.
# Port of the one-off results_revision/solos/scripts/strand_scan.sh + junctions.sh (CLsat revision, 2026-12-01); runs
# split on strand only (the junctions.sh rule; the one-off strand_runs.tsv also split on family).
#
# Usage: outside_strand.sh <intervals.tsv> <genomes.tsv> <queries_dir> <families.tsv> <out_dir>
#   intervals.tsv  id code contig start0 end      genomes.tsv  code fasta
#   queries_dir    <fam>x2.fa per family (outside_queries.sh)
# Output: <out_dir>/best.tsv      id code win_start1 family strand bits   (best hit per window)
#         <out_dir>/runs.tsv      id code n_runs n_junctions runs ("<n><strand><families>" space-separated)
#         <out_dir>/junctions.tsv id code contig junction_pos1 left_run right_run ("<n> <strand> <family of first window>")
# Environment: WIN [mono of the first family], STEP [WIN/2], WIN_BITS [40], MIN_RUN [4], CHUNK [40000], THREADS [8]
# Tools: ssearch36, samtools, gawk.
# =============================================================================
set -euo pipefail
[[ $# -eq 5 ]] || { echo "Usage: $0 <intervals.tsv> <genomes.tsv> <queries_dir> <families.tsv> <out_dir>" >&2; exit 1; }
IN=$1; GENOMES=$2; Q=$3; FAM=$4; OUT=$5
for t in ssearch36 samtools gawk; do command -v "$t" > /dev/null || { echo "$t not in PATH" >&2; exit 1; }; done
export LC_ALL=C
mono0=$(gawk -F'\t' '$1 != "" && $1 !~ /^#/ { print $2; exit }' "$FAM")
WIN=${WIN:-$mono0}; STEP=${STEP:-$(( WIN / 2 ))}; WIN_BITS=${WIN_BITS:-40}; MIN_RUN=${MIN_RUN:-4}
CHUNK=${CHUNK:-40000}; THREADS=${THREADS:-8}
mapfile -t FAMS < <(gawk -F'\t' '$1 != "" && $1 !~ /^#/ { print $1 }' "$FAM")
mkdir -p "$OUT"
# 1. windows, named id|code|contig:start1-end
: > "$OUT/windows.fa"
while IFS=$'\t' read -r code G; do
    [[ -n "$code" && "${code:0:1}" != "#" ]] || continue
    gawk -F'\t' -v OFS='\t' -v a="$code" -v W="$WIN" -v S="$STEP" \
        '$2 == a { for (s = $4; s + W <= $5 || s == $4; s += S) { e = (s + W < $5) ? s + W : $5; print $3 ":" s + 1 "-" e, $1 } }' \
        "$IN" > "$OUT/reg.$code.tsv"
    [[ -s "$OUT/reg.$code.tsv" ]] || { rm -f "$OUT/reg.$code.tsv"; continue; }
    cut -f1 "$OUT/reg.$code.tsv" > "$OUT/reg.$code.txt"
    samtools faidx "$G" -r "$OUT/reg.$code.txt" \
        | gawk -v a="$code" 'FNR == NR { id[$1] = $2; next } /^>/ { r = substr($1, 2); print ">" id[r] "|" a "|" r; next } { print }' \
            "$OUT/reg.$code.tsv" - >> "$OUT/windows.fa"
    rm -f "$OUT/reg.$code.tsv" "$OUT/reg.$code.txt"
done < "$GENOMES"
echo "windows: $(gawk '/^>/ { n++ } END { print n + 0 }' "$OUT/windows.fa")"
# 2. chunks; 3. search, best family/strand per window
rm -f "$OUT"/chunk*.fa
gawk -v d="$OUT" -v C="$CHUNK" '/^>/ { n++; if ((n - 1) % C == 0) { if (f) close(f); f = sprintf("%s/chunk%03d.fa", d, int((n - 1) / C)) } } { print > f }' "$OUT/windows.fa"
: > "$OUT/hits.tsv"
for c in "$OUT"/chunk*.fa; do
    [[ -e "$c" ]] || continue
    for fam in "${FAMS[@]}"; do
        ssearch36 -n -z 3 -E 1 -m 8C -T "$THREADS" -b 50000 -d 0 "$Q/${fam}x2.fa" "$c" 2> /dev/null \
            | gawk -F'\t' -v OFS='\t' -v f="$fam" '!/^#/ { print $2, f, ($7 > $8 ? "-" : "+"), $12 }' >> "$OUT/hits.tsv"
    done
done
gawk -F'\t' '{ if (!($1 in b) || $4 > b[$1]) { b[$1] = $4; h[$1] = $0 } } END { for (k in h) print h[k] }' "$OUT/hits.tsv" \
    | gawk -F'\t' -v OFS='\t' '{ split($1, x, "|"); split(x[3], y, ":"); split(y[2], z, "-"); print x[1], x[2], z[1], $2, $3, $4 }' \
    | sort -t$'\t' -k1,1 -k3,3n > "$OUT/best.tsv"
# 4. runs on one strand, junctions; contig taken from the interval table
: > "$OUT/junctions.tsv"; : > "$OUT/runs.tsv"                 # tables of an earlier run never survive
gawk -F'\t' -v OFS='\t' -v T="$WIN_BITS" -v R="$MIN_RUN" -v RUNS="$OUT/runs.tsv" -v JX="$OUT/junctions.tsv" '
  FNR == NR { ctg[$1] = $3; next }
  function flush(   i, nj, o) {
      nj = 0; o = ""
      for (i = 1; i <= k; i++) o = o (i > 1 ? " " : "") n[i] s[i] fl[i]
      for (i = 1; i < k; i++) if (n[i] >= R && n[i + 1] >= R && s[i] != s[i + 1]) {
          nj++; print id, asm, ctg[id], st[i + 1], n[i] " " s[i] " " f[i], n[i + 1] " " s[i + 1] " " f[i + 1] > JX }
      print id, asm, k, nj, o > RUNS }
  $6 + 0 < T { next }
  { if ($1 != id) { if (id != "") flush(); id = $1; asm = $2; k = 0; last = "" }
    if ($5 != last) { k++; s[k] = $5; n[k] = 0; f[k] = $4; fl[k] = ""; delete seen; st[k] = $3; last = $5 }
    n[k]++; if (!(($4) in seen)) { seen[$4] = 1; fl[k] = fl[k] ":" $4 } }
  END { if (id != "") flush() }' "$IN" "$OUT/best.tsv"
echo "intervals with windows above $WIN_BITS bits: $(wc -l < "$OUT/runs.tsv"); junctions: $(wc -l < "$OUT/junctions.tsv") in $(cut -f1 "$OUT/junctions.tsv" | sort -u | wc -l) intervals"
rm -f "$OUT"/chunk*.fa "$OUT/hits.tsv"
