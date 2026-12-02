#!/usr/bin/env bash
# =============================================================================
# Stage 22 outside, step b2: threshold from the controls, then classes of the copies outside the catalogue.
#
# Threshold (self-test, owner 2026-12-02): each control search (one genome x one shuffled replicate) contributes its best
# rescored cluster; a Gumbel (extreme-value) distribution is fitted to these maxima by moments (scale b = sd*sqrt(6)/pi,
# location u = mean - 0.5772157*b) and the threshold is the score one control search exceeds once in RARITY searches,
# u - b*ln(-ln(1 - 1/RARITY)), never below the highest control seen (+0.1). MIN_BITS given = a fixed threshold instead
# (the stage still stops if a control cluster reaches it). Real clusters within BORDER bits of the threshold (either
# side) are listed as borderline: a threshold that cuts through real copies needs a look.
#
# Classes of the kept real clusters (bits >= threshold):
#   hapdup_array the copy overlaps a catalogue locus removed by the haplotype-duplicate rule (stage 16): found again
#   array_part   gap to the nearest catalogue locus <= TAIL_MONO monomers of the copy's family (one expansion window)
#   near         gap <= NEAR_BP
#   dispersed    farther, or no catalogue locus on the contig
# Usage: outside_classify.sh <clusters_all.tsv> <removed.bed> <out.tsv>
#   removed.bed  contig start0 end locus code of the loci removed by the haplotype-duplicate rule (may be empty)
# Output: <out.tsv> = the kept rows of clusters_all.tsv (set real) with a column `class` added;
#         <dir of out.tsv>/threshold.tsv (key value: the fit, the threshold, borderline copies)
# Environment: MIN_BITS [unset = self-test], RARITY [1000], BORDER [5], TAIL_MONO [3], NEAR_BP [20000]
# Tools: bedtools, gawk.
# =============================================================================
set -euo pipefail
[[ $# -eq 3 ]] || { echo "Usage: $0 <clusters_all.tsv> <removed.bed> <out.tsv>" >&2; exit 1; }
CL=$1; RM=$2; OUT=$3
MIN_BITS=${MIN_BITS:-}; RARITY=${RARITY:-1000}; BORDER=${BORDER:-5}; TAIL_MONO=${TAIL_MONO:-3}; NEAR_BP=${NEAR_BP:-20000}
export LC_ALL=C
TH=$(dirname "$OUT")/threshold.tsv
# threshold.tsv and the threshold value (last line of stdout)
t=$(gawk -F'\t' -v FIX="$MIN_BITS" -v R="$RARITY" -v B="$BORDER" -v TH="$TH" '
  NR == 1 { next }
  $2 != "real" { k = $3 SUBSEP $2; if (!(k in mx) || $17 + 0 > mx[k]) mx[k] = $17 + 0; next }
  { real[++nr] = $17 + 0; rid[nr] = $1 }
  END {
      n = 0; s = 0; top = 0
      for (k in mx) { n++; s += mx[k]; if (mx[k] > top) top = mx[k] }
      if (FIX != "") { t = FIX + 0; how = "fixed (outside.min_bits)" }
      else {
          if (n < 2) { print "outside_classify: the self-test needs >= 2 control searches (outside.control_shuffles), or set outside.min_bits" > "/dev/stderr"; exit 1 }
          m = s / n; v = 0; for (k in mx) v += (mx[k] - m) ^ 2; sd = sqrt(v / (n - 1))
          b = sd * sqrt(6) / 3.141592653589793; u = m - 0.5772156649 * b
          t = u - b * log(-log(1 - 1 / R)); how = "self-test (Gumbel fit to the control maxima, 1 in " R " searches)"
          if (t < top + 0.1) { t = top + 0.1; how = how ", raised to the highest control + 0.1" }
      }
      if (n > 0 && top >= t) { printf "outside_classify: a control cluster scores %s bits, not below the threshold %.1f\n", top, t > "/dev/stderr"; exit 1 }
      printf "key\tvalue\n" > TH
      printf "method\t%s\n", how > TH
      printf "control_searches\t%d\n", n > TH
      if (n > 1 && FIX == "") { printf "control_mean\t%.2f\ncontrol_sd\t%.2f\ngumbel_location\t%.2f\ngumbel_scale\t%.3f\n", m, sd, u, b > TH }
      printf "control_max\t%s\nthreshold\t%.1f\n", top, t > TH
      nb = 0; bl = ""
      for (i = 1; i <= nr; i++) if (real[i] >= t - B && real[i] < t + B) { nb++; bl = bl (bl == "" ? "" : ",") rid[i] "(" real[i] ")" }
      printf "borderline_within_%s_bits\t%d\nborderline_copies\t%s\n", B, nb, (bl == "" ? "-" : bl) > TH
      close(TH)
      printf "threshold %.1f bits; %s; %d control searches, highest %s; borderline real clusters (+-%s bits): %d %s\n", t, how, n, top, B, nb, bl > "/dev/stderr"
      printf "%.1f\n", t
  }' "$CL")
tmp=$(mktemp -d "${TMPDIR:-/tmp}/outside_classify.XXXXXX"); trap 'rm -rf -- "$tmp"' EXIT
gawk -F'\t' -v OFS='\t' -v t="$t" 'NR > 1 && $2 == "real" && $17 + 0 >= t { print $4, $5, $6, $1 }' "$CL" | sort -k1,1 -k2,2n > "$tmp/kept.bed"
: > "$tmp/hd.ids"
if [[ -s "$RM" ]]; then bedtools intersect -u -a "$tmp/kept.bed" -b "$RM" | cut -f4 > "$tmp/hd.ids"; fi
gawk -F'\t' -v OFS='\t' -v t="$t" -v tm="$TAIL_MONO" -v nb="$NEAR_BP" -v HD="$tmp/hd.ids" '
  BEGIN { while ((getline l < HD) > 0) hd[l] = 1 }
  NR == 1 { print $0, "class"; next }
  $2 == "real" && $17 + 0 >= t {
      d = $22 + 0; m = $20 + 0
      c = ($1 in hd) ? "hapdup_array" : (d >= 0 && d <= tm * m) ? "array_part" : (d >= 0 && d <= nb) ? "near" : "dispersed"
      print $0, c; n[c]++ }
  END { for (k in n) printf "%s %d\n", k, n[k] > "/dev/stderr" }' "$CL" > "$tmp/kept.tsv"
# stable ids (owner 2026-12-02): the search numbers every cluster, also those below the threshold, so its ids move with
# the search noise; kept copies are renumbered S<code>00001.. per genome in the assembly's contig order (.fai) and start.
# <dir of out>/copy_ids.tsv: id cluster code contig start0 end. GENOMES (genomes.tsv) gives the .fai; without it,
# contigs are ordered by name.
IDS=$(dirname "$OUT")/copy_ids.tsv
gawk -F'\t' -v OFS='\t' -v GT="${GENOMES:-}" -v IDS="$IDS" '
  BEGIN {
      if (GT != "") while ((getline l < GT) > 0) { split(l, g, "\t"); if (g[1] == "" || g[1] ~ /^#/) continue
          fai = g[2] ".fai"; k = 0; while ((getline x < fai) > 0) { split(x, c, "\t"); ord[g[1], c[1]] = ++k } close(fai) }
  }
  NR == 1 { hdr = $0; next }
  { n++; row[n] = $0; key[n] = sprintf("%s\t%012d\t%s\t%012d", $3, ((($3, $4) in ord) ? ord[$3, $4] : 0), $4, $5 + 0) }
  END {
      for (i = 1; i <= n; i++) idx[i] = key[i] "\t" sprintf("%06d", i)
      asort(idx)
      print hdr
      printf "id\tcluster\tcode\tcontig\tstart0\tend\n" > IDS
      for (j = 1; j <= n; j++) {
          i = substr(idx[j], length(idx[j]) - 5) + 0; split(row[i], f, "\t")
          id = sprintf("S%s%05d", f[3], ++cnt[f[3]])
          printf "%s\t%s\t%s\t%s\t%s\t%s\n", id, f[1], f[3], f[4], f[5], f[6] > IDS
          sub(/^[^\t]*/, id, row[i]); print row[i]
      }
  }' "$tmp/kept.tsv" > "$OUT"
# borderline list in threshold.tsv: kept copies by their new id, clusters below the threshold as "cluster(bits, not kept)"
gawk -F'\t' -v OFS='\t' 'FNR == NR { if (FNR > 1) id[$2] = $1; next }
  $1 == "borderline_copies" && $2 != "-" { n = split($2, a, ","); s = ""
      for (i = 1; i <= n; i++) { c = a[i]; sub(/\(.*/, "", c); b = a[i]; sub(/^[^(]*/, "", b)
          s = s (i > 1 ? "," : "") ((c in id) ? id[c] b : c substr(b, 1, length(b) - 1) ", not kept)") }
      $2 = s }
  { print }' "$IDS" "$TH" > "$tmp/th" && cp "$tmp/th" "$TH"
echo "threshold $t bits; kept copies: $(( $(wc -l < "$OUT") - 1 )); ids: $IDS; $(gawk -F'\t' '$1 == "borderline_copies" { print "borderline: " $2 }' "$TH")"
