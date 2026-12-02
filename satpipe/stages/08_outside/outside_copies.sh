#!/usr/bin/env bash
# =============================================================================
# Stage 22 outside, step b: search hits -> clusters -> rescored clusters, for the real queries and each shuffled
# replicate (control). Port of the one-off results_revision/solos/scripts/20_copies.sh (CLsat revision, 2026-11-11):
# same commands, paths and per-family monomer lengths from arguments instead of constants.
#
# Hits of the families of one set are merged by position (gap <= MERGE_GAP). Each cluster is scored with the
# stage-18 command (ssearch36 -n -z 3 -m 8C -E 1000; a tiny library gives fixed statistics, so bit scores are
# comparable between searches): real clusters against the sub-subfamily consensuses, control clusters against the
# shuffled consensuses of their replicate. Sub-subfamily = best bits; family = sub-subfamily name before the first
# dot. Distance to the nearest catalogue locus and the overlapping genome-wide TRF call are added.
#
# Usage: outside_copies.sh <genomes.tsv> <families.tsv> <subx_dir> <search_dir> <queries_dir> <trf_list.tsv> <out_dir>
#   genomes.tsv   code fasta          families.tsv  family mono consensus
#   subx_dir      one FASTA per sub-subfamily consensus (single monomer)
#   search_dir    outside_search.sh output (<code>.<query>.bed, <code>.loci.bed)
#   trf_list.tsv  code <TAB> TRF .dat path (genome-wide calls; several lines per code allowed)
# Output: <out_dir>/clusters_all.tsv (header below), <out_dir>/control_counts.tsv
# Environment: SHUFFLES [5], MERGE_GAP [30], THREADS [8]
# Tools: ssearch36, samtools, bedtools, gawk.
# =============================================================================
set -euo pipefail
[[ $# -eq 7 ]] || { echo "Usage: $0 <genomes.tsv> <families.tsv> <subx_dir> <search_dir> <queries_dir> <trf_list.tsv> <out_dir>" >&2; exit 1; }
GENOMES=$1; FAM=$2; SUBX=$3; R=$4; Q=$5; TRFL=$6; O=$7
SHUFFLES=${SHUFFLES:-5}; MERGE_GAP=${MERGE_GAP:-30}; THREADS=${THREADS:-8}
for t in ssearch36 samtools bedtools gawk; do command -v "$t" > /dev/null || { echo "$t not in PATH" >&2; exit 1; }; done
export LC_ALL=C
mkdir -p "$O"
mapfile -t FAMS < <(gawk -F'\t' '$1 != "" && $1 !~ /^#/ { print $1 }' "$FAM")
MONOS=$(gawk -F'\t' '$1 != "" && $1 !~ /^#/ { printf "%s%s=%s", (n++ ? "," : ""), $1, $2 }' "$FAM")
SETS=(real); for ((k = 1; k <= SHUFFLES; k++)); do SETS+=("shuf$k"); done
# scoring libraries: sub-subfamily consensuses (real), shuffled family consensuses per replicate (control)
: > "$O/lib.real.fa"
for f in "$SUBX"/*.fa; do n=$(basename "$f" .fa); gawk -v N="$n" '{ sub(/\r$/, "") } /^>/ { next } { s = s $0 } END { printf ">%s\n%s\n", N, s }' "$f" >> "$O/lib.real.fa"; done
for ((k = 1; k <= SHUFFLES; k++)); do
    : > "$O/lib.shuf$k.fa"
    for fam in "${FAMS[@]}"; do gawk -v P="shuf${k}_" '/^>/ { sub("^>" P, ">"); sub(/_x2$/, ""); print; next } { print }' "$Q/shuf${k}_${fam}x2.fa" >> "$O/lib.shuf$k.fa"; done
done
printf 'id\tset\tcopy\tcontig\tstart0\tend\tlen\tsear_bits\tsear_pid\tn_hits\tstrand\tsear_families\tsubfamily\tfamily\tpid\taln\tbits\tsecond\tsecond_bits\tmono\tn_mono\tdist_locus\tnearest_locus\ttrf_period\ttrf_copies\ttrf_span\n' > "$O/clusters_all.tsv"
mkdir -p "$O/trf"
while IFS=$'\t' read -r code G; do
    [[ -n "$code" && "${code:0:1}" != "#" ]] || continue
    [[ -s "$R/$code.${FAMS[0]}x2.bed" ]] || continue
    # rebuilt every run (a BED of an earlier run may come from other TRF files); a listed file that is gone is skipped
    gawk -F'\t' -v c="$code" '$1 == c { print $2 }' "$TRFL" | while read -r d; do if [[ -e "$d" ]]; then cat "$d"; fi; done \
        | gawk -v OFS='\t' '/^Sequence:/ { c = $2; next } /^[0-9]/ { print c, $1 - 1, $2, $3, $4 }' | sort -k1,1 -k2,2n > "$O/trf/$code.bed"
    for set in "${SETS[@]}"; do
        p=""; pre=S; if [[ $set != real ]]; then p="${set}_"; pre="X${set#shuf}"; fi
        [[ -e "$R/$code.${p}${FAMS[0]}x2.bed" ]] || continue
        T=$O/$code.$set
        for fam in "${FAMS[@]}"; do gawk -v OFS='\t' -v F="$fam" '{ print $1, $2, $3, F, $7, $6, $4 }' "$R/$code.${p}${fam}x2.bed"; done \
            | sort -k1,1 -k2,2n | bedtools merge -d "$MERGE_GAP" -c 5,7,5,6,4 -o max,max,count,distinct,distinct -i - \
            | gawk -v OFS='\t' -v C="$code" -v P="$pre" '{ printf "%s%s%05d\t", P, C, ++n; print }' \
            | gawk -v OFS='\t' '{ print $2, $3, $4, $1, $5, $6, $7, $8, $9 }' > "$T.raw.bed"
        n=$(wc -l < "$T.raw.bed"); echo "$code $set clusters: $n"
        [[ $n -gt 0 ]] || continue
        if [[ -s "$R/$code.loci.bed" ]]; then
            bedtools closest -d -t first -a "$T.raw.bed" -b "$R/$code.loci.bed" | gawk -v OFS='\t' '{ print $4, $NF, ($(NF-1) == "." ? "NA" : $(NF-1)) }' > "$T.dist"
        else gawk -v OFS='\t' '{ print $4, -1, "NA" }' "$T.raw.bed" > "$T.dist"; fi
        bedtools intersect -wao -a "$T.raw.bed" -b "$O/trf/$code.bed" \
            | gawk -v OFS='\t' '{ id = $4; ov = $NF; if (!(id in b) || ov > b[id]) { b[id] = ov; p[id] = (ov > 0 ? $(NF-2) : "NA"); c[id] = (ov > 0 ? $(NF-1) : "NA"); s[id] = (ov > 0 ? $(NF-3) - $(NF-4) : 0) } } END { for (i in b) print i, p[i], c[i], s[i] }' > "$T.trf"
        gawk '{ print $1 ":" $2 + 1 "-" $3 }' "$T.raw.bed" > "$T.reg"
        samtools faidx "$G" -r "$T.reg" | gawk -v BED="$T.raw.bed" 'BEGIN { while ((getline l < BED) > 0) { split(l, a, "\t"); id[++k] = a[4] } } /^>/ { print ">" id[++r]; next } { print toupper($0) }' > "$T.fa"
        ssearch36 -n -z 3 -m 8C -E 1000 -T "$THREADS" "$T.fa" "$O/lib.$set.fa" > "$T.m8"
        gawk -F'\t' -v OFS='\t' -v C="$code" -v S="$set" -v DIST="$T.dist" -v TRF="$T.trf" -v MONOS="$MONOS" '
          BEGIN { while ((getline l < DIST) > 0) { split(l, a, "\t"); d[a[1]] = a[2]; dl[a[1]] = a[3] }
                  while ((getline l < TRF) > 0) { split(l, a, "\t"); tp[a[1]] = a[2]; tc[a[1]] = a[3]; ts[a[1]] = a[4] }
                  nm = split(MONOS, mm, ","); for (i = 1; i <= nm; i++) { split(mm[i], kv, "="); mono[kv[1]] = kv[2] + 0 }
                  split(mm[1], kv, "="); mono0 = kv[2] + 0 }    # fallback: the first family of families.tsv
          FILENAME == ARGV[1] { if ($0 == "" || $0 ~ /^#/) next; b = $12 + 0
            if (!(($1, $2) in hb)) { hn[$1]++; ho[$1, hn[$1]] = $2; hb[$1, $2] = -1 }
            if (b > hb[$1, $2]) { hb[$1, $2] = b; hp[$1, $2] = $3; ha[$1, $2] = $4 } next }
          { id = $4; n = hn[id] + 0; s1 = ""; s2 = ""
            for (i = 1; i <= n; i++) { s = ho[id, i]; if (s1 == "" || hb[id, s] > hb[id, s1]) { s2 = s1; s1 = s } else if (s2 == "" || hb[id, s] > hb[id, s2]) { s2 = s } }
            if (s1 != "") { fam = s1; sub(/\..*/, "", fam); pid = hp[id, s1]; al = ha[id, s1]; bits = hb[id, s1] } else { s1 = "NA"; fam = "NA"; pid = "NA"; al = 0; bits = 0 }
            if (s2 != "") { sb = hb[id, s2] } else { s2 = "NA"; sb = "NA" }
            m = (fam in mono) ? mono[fam] : mono0
            print id, S, C, $1, $2, $3, $3 - $2, $5, $6, $7, $8, $9, s1, fam, pid, al, bits, s2, sb, m, sprintf("%.1f", ($3 - $2) / m), d[id], dl[id], tp[id], tc[id], ts[id] }' "$T.m8" "$T.raw.bed" >> "$O/clusters_all.tsv"
    done
done < "$GENOMES"
echo "clusters: $(( $(wc -l < "$O/clusters_all.tsv") - 1 ))"
# control: best rescored bits per genome and set, and counts above a ladder of thresholds
gawk -F'\t' -v OFS='\t' 'BEGIN { n = split("30 40 50 60 70 80 100", T, " ") }
  NR > 1 { k = $3 OFS $2; if (!(k in seen)) { seen[k] = 1; ord[++m] = k } if ($17 > mx[k]) mx[k] = $17; for (i = 1; i <= n; i++) if ($17 >= T[i]) c[k, i]++ }
  END { printf "copy\tset\tmax_bits"; for (i = 1; i <= n; i++) printf "\tge%s", T[i]; print ""
        for (j = 1; j <= m; j++) { k = ord[j]; printf "%s\t%s", k, mx[k]; for (i = 1; i <= n; i++) printf "\t%d", c[k, i] + 0; print "" } }' \
    "$O/clusters_all.tsv" > "$O/control_counts.tsv"
