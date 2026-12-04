#!/bin/bash
#SBATCH -J molly_hw -c 16 --mem=32G -t 03:00:00 -o /scratch/sk4386/molly_final/s22/readcheck/molly_hw.%j.out
# Follow-up of molly_empty_readcheck.sh (owner 2026-12-04 "yes"): for the copies where formosa reads fit only one of the
# two formosa haplotype lengths, cut the two windows from EACH formosa haplotype assembly (Flat, Fmex) at the places the
# trace projected, and measure the distance between them in formosa reads again.
# Window places (outside_trace.sh lines 73-74: pL = L inner end + dL on +, - dL on -; pR = R inner end - dR on +, + dR on -):
#   source assembly: L = s-dL-400 .. s-1-dL, R = e+1+dR .. e+dR+400
#   target, strand +: L = pL-dL-399 .. pL-dL, R = pR+dR .. pR+dR+399
#   target, strand -: L = pL+dL .. pL+dL+399 (reverse complement), R = pR-dR-399 .. pR-dR (reverse complement)
# so L precedes R in the source orientation, and the assembly distance between them is D = gap + dL + dR.
# Per copy and haplotype: assembly D, formosa reads carrying both windows (distances), reads carrying L only, R only.
# Control: a haplotype that is the copy's source uses the same windows as molly_empty_readcheck.sh.
# Usage: sbatch molly_hapwindows.sh <ids.txt> [toy]   (toy: first 3 ids, first 100,000 reads)
set -euo pipefail
trap 'echo "ERR line $LINENO" >&2' ERR
IDS=$(readlink -f "$1")
MODE=${2:-full}
HAPS=${HAPS:-Flat Fmex}; LABEL=${LABEL:-formosa}   # assemblies to cut windows from, and the read set (env FQ)
M=/scratch/sk4386/molly_final; RUN=$M/run_loci_s22; O=$RUN/outside; T=$O/trace
W=$M/s22/readcheck/hapwin_${LABEL}_$MODE; FQ=${FQ:-/scratch/sk4386/molly_asm/reads/formosa.SRR36680768.fastq.gz}
export PATH=/scratch/sk4386/envs/satwf/bin:/home/sk4386/.conda/envs/bioinfo/bin:/scratch/sk4386/envs/molly/bin:$PATH LC_ALL=C
export TMPDIR=$M/s22/tmp; mkdir -p "$TMPDIR"
rm -rf -- "$W"; mkdir -p "$W"; cd "$W" || exit 1
[ "$MODE" = toy ] && { head -3 "$IDS" > "$W/ids_toy.txt"; IDS=$W/ids_toy.txt; }
echo "node $(hostname); assemblies: $HAPS; reads: $FQ"
declare -A GF; while IFS=$'\t' read -r c g; do GF[$c]=$g; done < "$RUN/tables/genomes.tsv"
# places: id hap contig strand Lfrom Lto Rfrom Rto D   (source: from trace_in; target: from status.tsv hits)
gawk -F'\t' -v OFS='\t' -v H="$HAPS" '
  BEGIN { n = split(H, hh, " "); for (i = 1; i <= n; i++) want_h[hh[i]] = 1 }
  FILENAME ~ /ids/         { want[$1] = 1; next }
  FILENAME ~ /flanks_used/ { split($2,a,"="); split($3,b,"="); dL[$1]=a[2]; dR[$1]=b[2]; next }
  FILENAME ~ /trace_in/    { if ($1 in want && ($2 in want_h)) { s=$4; e=$5; d1=dL[$1]; d2=dR[$1]
                               print $1, $2, $3, "+", s-d1-400, s-1-d1, e+1+d2, e+d2+400, (e-s+1)+d1+d2 }; next }
  ($1 in want) && ($5 in want_h) && $9 != "NA" {
      split($6, x, ":"); split($7, y, ":"); st = x[3]; pL = x[2]; pR = y[2]; d1 = dL[$1]; d2 = dR[$1]
      if (st == "+") print $1, $5, x[1], "+", pL-d1-399, pL-d1, pR+d2, pR+d2+399, $9+d1+d2
      else           print $1, $5, x[1], "-", pL+d1, pL+d1+399, pR-d2-399, pR-d2, $9+d1+d2 }' \
  "$IDS" "$T/flanks_used.tsv" "$O/trace_in.tsv" "$T/status.tsv" > places.tsv
echo "places: $(wc -l < places.tsv)"
[ -s places.tsv ] || { echo "FATAL: no places"; exit 1; }
rc() { rev | tr ACGTacgtNn TGCAtgcaNn; }
seqof() { samtools faidx "${GF[$1]}" "$2:$3-$4" | gawk 'NR>1' | tr -d '\n'; }
: > windows.fa
while IFS=$'\t' read -r id hap c st l1 l2 r1 r2 D; do
  if [ "$st" = + ]; then sL=$(seqof $hap "$c" $l1 $l2); sR=$(seqof $hap "$c" $r1 $r2)
  else sL=$(seqof $hap "$c" $l1 $l2 | rc); sR=$(seqof $hap "$c" $r1 $r2 | rc); fi
  [ ${#sL} -eq 400 ] && [ ${#sR} -eq 400 ] || { echo "FATAL: window length $id $hap ${#sL} ${#sR}"; exit 1; }
  printf '>%s|%s_L\n%s\n>%s|%s_R\n%s\n' "$id" "$hap" "$sL" "$id" "$hap" "$sR" >> windows.fa
done < places.tsv
echo "windows: $(gawk '/^>/' windows.fa | wc -l)"
# formosa reads; all hits kept (a read may carry the windows of both haplotypes: they are near-identical)
if [ "$MODE" = toy ]; then pigz -dc "$FQ" | gawk 'NR <= 400000'; else pigz -dc -p 4 "$FQ"; fi | minimap2 -c -x map-hifi -t 12 -N 5 windows.fa - 2> mm.log | \
  gawk -F'\t' -v OFS='\t' '($9-$8) >= 350 && $10/$11 >= 0.90 { print $1, $3, $4, $5, $6, $8, $9, $10/$11 }' > hits.tsv
echo "hits: $(wc -l < hits.tsv) from $(gawk '{n[$1]=1} END{print length(n)}' hits.tsv) reads"
# per read and window set: best hit per window; distance when both
gawk -F'\t' -v OFS='\t' '
  { w = $5; side = substr(w, length(w)); set = substr(w, 1, length(w) - 2); k = $1 SUBSEP set SUBSEP side
    if (!(k in idn) || $8 > idn[k]) { idn[k] = $8; qs[k] = $2; qe[k] = $3; str[k] = $4; ts[k] = $6; te[k] = $7 } ; seen[$1 SUBSEP set] = 1 }
  END { for (rs in seen) { split(rs, a, SUBSEP); r = a[1]; set = a[2]; kL = r SUBSEP set SUBSEP "L"; kR = r SUBSEP set SUBSEP "R"
          hasL = (kL in idn); hasR = (kR in idn)
          if (hasL && hasR && str[kL] == str[kR]) {
            iL = (str[kL] == "+") ? qe[kL] + (400 - te[kL]) : qs[kL] - (400 - te[kL])
            iR = (str[kR] == "+") ? qs[kR] - ts[kR] : qe[kR] + ts[kR]
            d = (str[kL] == "+") ? iR - iL : iL - iR
            print set, "both", d, r, idn[kL], idn[kR] }
          else if (hasL && hasR) print set, "both_strand_differ", "NA", r, idn[kL], idn[kR]
          else print set, (hasL ? "L_only" : "R_only"), "NA", r, (hasL ? idn[kL] : "NA"), (hasR ? idn[kR] : "NA") } }' hits.tsv > per_read.tsv
# summary per copy and haplotype
gawk -F'\t' -v OFS='\t' '
  FILENAME == "places.tsv" { k = $1 "|" $2; D[k] = $9; order[++n] = k; next }
  { if ($2 == "both") { d[$1] = d[$1] (d[$1] == "" ? "" : ",") $3; nb[$1]++ } else if ($2 == "L_only") nl[$1]++; else if ($2 == "R_only") nr[$1]++; else nx[$1]++ }
  END { print "id|hap", "D_assembly", "reads_both", "fit_D", "L_only", "R_only", "strand_differ", "distances"
        for (i = 1; i <= n; i++) { k = order[i]; m = split(d[k], v, ","); asort(v); f = 0; s = ""
          t = (D[k] * 0.02 > 10) ? D[k] * 0.02 : 10
          for (j = 1; j <= m; j++) { s = s (j > 1 ? "," : "") v[j]; x = v[j] - D[k]; if (x < 0) x = -x; if (x <= t) f++ }
          print k, D[k], nb[k] + 0, f, nl[k] + 0, nr[k] + 0, nx[k] + 0, s } }' places.tsv per_read.tsv > hap_summary.tsv
gawk -F'\t' '{ print substr($0, 1, 250) }' hap_summary.tsv
echo HAPWIN_DONE
