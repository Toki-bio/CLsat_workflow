#!/bin/bash
#SBATCH -J molly_rc2A -c 32 --mem=64G -t 04:00:00 -o /scratch/sk4386/molly_final/s22/readcheck2/molly_rc2A.%j.out
# =============================================================================
# Molly stage-22 trace, read check part A (2026-12-04, owner: "can you check them?" about trace rows other than empty).
# NOTES (think first)
#  Goal: for every copy with a present / other_sequence / flanks_too_far row, is the window distance D (bases between
#    the two 400-bp single-copy windows) of EACH assembly where both flanks were placed supported by its own fish's
#    HiFi reads? (source assembly included: it is the comparator and the positive control).
#  Data: run_loci_s22/outside/trace/{status,flanks_used}.tsv, ../trace_in.tsv, genomes.tsv; reads lat/mex/formosa
#    (formosa reads = Flat + Fmex).
#  Method: windows cut from the assembly being tested (lesson 1), at the trace's projected places
#    (target +: L = pL-dL-399..pL-dL, R = pR+dR..pR+dR+399; -: L = pL+dL..pL+dL+399, R = pR-dR-399..pR-dR, both rc;
#     source: L = s-dL-400..s-1-dL, R = e+1+dR..e+dR+400); D = gap+dL+dR (target), len+dL+dR (source).
#    minimap2 -c -x map-hifi -N 20 -p 0.5, windows = reference, reads = query; hit >= 350 bp, matches/blocklen >= 0.90;
#    per read and window set: best hit per side, same strand, right order -> distance; D supported when >= 2 reads
#    within 2 % (>= 10 bp).
#  Would prove me wrong: source places (assembly made from these reads) failing often -> the test, not the trace, is
#    broken; permuted D values being "supported" -> the tolerance is too loose.
#  Controls: (1) source windows equal the trace's own fl/<id>.fa windows (coordinate oracle); (2) target windows align
#    to the source windows (projection oracle); (3) source places as positive control; (4) permuted D as negative
#    control; (5) flanks_too_far: reads spanning window + 3 kb inward, same for the source places of those copies.
# Usage: sbatch molly_rc2_A.sh [toy]   (toy: 3 copies per status, first 100,000 reads of each set)
# =============================================================================
set -euo pipefail
trap 'echo "ERR line $LINENO: $BASH_COMMAND" >&2' ERR
MODE=${1:-full}
M=/scratch/sk4386/molly_final; RUN=$M/run_loci_s22; O=$RUN/outside; T=$O/trace
W=$M/s22/readcheck2/A_$MODE; R=/scratch/sk4386/molly_asm/reads
export PATH=/scratch/sk4386/envs/satwf/bin:/home/sk4386/.conda/envs/bioinfo/bin:/scratch/sk4386/envs/molly/bin:$PATH LC_ALL=C
export TMPDIR=$M/s22/tmp; mkdir -p "$TMPDIR"
rm -rf -- "$W"; mkdir -p "$W"; cd "$W" || exit 1
for t in minimap2 samtools gawk pigz; do command -v $t > /dev/null || { echo "$t not in PATH"; exit 1; }; done
echo "node $(hostname); minimap2 $(minimap2 --version); mode $MODE"
declare -A GF; while IFS=$'\t' read -r c g; do GF[$c]=$g; done < "$RUN/tables/genomes.tsv"
declare -A RD=( [lat]=$R/latipinna.SRR36676996.fastq.gz [mex]=$R/mexicana.SRR36680757.fastq.gz [formosa]=$R/formosa.SRR36680768.fastq.gz )

# 1. places: id role asm contig strand l1 l2 r1 r2 D gap bounds   (role = src or the target row's status)
gawk -F'\t' -v OFS='\t' -v mode=$MODE -v G="$RUN/tables/genomes.tsv" '
  BEGIN { while ((getline l < G) > 0) { split(l, a, "\t"); f = a[2] ".fai"
            while ((getline m < f) > 0) { split(m, b, "\t"); clen[a[1] SUBSEP b[1]] = b[2] }; close(f) } }
  FILENAME ~ /flanks_used/ { split($2,a,"="); split($3,b,"="); dL[$1]=a[2]; dR[$1]=b[2]; next }
  FILENAME ~ /trace_in/    { src[$1]=$2; c[$1]=$3; s[$1]=$4; e[$1]=$5; ord[++n]=$1; next }
  $8=="present" || $8=="other_sequence" || $8=="flanks_too_far" {
      if (mode == "toy") { if (!($1 in pick)) { if (nt[$8] >= 3 || ($8=="flanks_too_far" && $9 < -2000)) next; nt[$8]++; pick[$1]=1 } }
      split($6, x, ":"); split($7, y, ":"); st = x[3]; pL = x[2]; pR = y[2]; d1 = dL[$1]; d2 = dR[$1]
      if (st == "+") r = $1 OFS $8 OFS $5 OFS x[1] OFS "+" OFS pL-d1-399 OFS pL-d1 OFS pR+d2 OFS pR+d2+399
      else           r = $1 OFS $8 OFS $5 OFS x[1] OFS "-" OFS pL+d1 OFS pL+d1+399 OFS pR-d2-399 OFS pR-d2
      rows[$1] = rows[$1] r OFS ($9+d1+d2) OFS $9 "\n"; has[$1] = 1 }
  function bnd(line,   z) { split(line, z, "\t"); lo = (z[6] < z[8]) ? z[6] : z[8]; hi = (z[7] > z[9]) ? z[7] : z[9]
      return (lo >= 1 && hi <= clen[z[3] SUBSEP z[4]]) ? "ok" : "oob" }
  END { for (i = 1; i <= n; i++) { id = ord[i]; if (!(id in has)) continue
          d1 = dL[id]; d2 = dR[id]; len = e[id]-s[id]+1
          l = id OFS "src" OFS src[id] OFS c[id] OFS "+" OFS s[id]-d1-400 OFS s[id]-1-d1 OFS e[id]+1+d2 OFS e[id]+d2+400 OFS len+d1+d2 OFS len
          print l, bnd(l)
          m = split(rows[id], rr, "\n"); for (j = 1; j < m; j++) print rr[j], bnd(rr[j]) } }' \
  "$T/flanks_used.tsv" "$O/trace_in.tsv" "$T/status.tsv" > places.tsv
echo "places: $(gawk -F'\t' '{n[$2" "$12]++} END{for(k in n) printf "%s=%d  ", k, n[k]}' places.tsv)"

# 2. windows from the assembly of each place (one samtools faidx call per assembly and strand; renamed by order)
rename_fa() { gawk 'NR==FNR { nm[NR] = $0; next } /^>/ { k++; if (k > 1) print sq; print ">" nm[k]; sq = ""; next } { sq = sq $0 } END { if (k) print sq }' "$1" -; }
: > windows.fa
for a in lat mex Flat Fmex; do
  gawk -F'\t' -v a=$a -v W="$W" '$3==a && $12=="ok" { k = ($5=="+") ? "p" : "m"
      print $4":"$6"-"$7 > (W "/reg_" k); print $1"|"$2"|"a"_L" > (W "/nm_" k)
      print $4":"$8"-"$9 > (W "/reg_" k); print $1"|"$2"|"a"_R" > (W "/nm_" k) }' places.tsv
  [ -s reg_p ] && samtools faidx "${GF[$a]}" -r reg_p | rename_fa nm_p >> windows.fa
  [ -s reg_m ] && samtools faidx "${GF[$a]}" -r reg_m -i | rename_fa nm_m >> windows.fa
  rm -f reg_p reg_m nm_p nm_m
done
gawk '/^>/ { n++; next } length($0) != 400 { print "FATAL: window length " length($0); bad = 1 } END { print "windows: " n; exit bad }' windows.fa

# control 1: source windows equal the trace's own fl/<id>.fa (same id, same side)
gawk -v T="$T" '/^>/ { split(substr($0, 2), a, "|"); id = a[1]; role = a[2]; side = substr($0, length($0)); next }
  role == "src" { f = T "/fl/" id ".fa"; delete fl; while ((getline l < f) > 0) { if (l ~ /^>/) k = substr(l, length(l)); else fl[k] = toupper(l) }; close(f)
                  n++; if (toupper($0) == fl[side]) eq++; else if (bad++ < 5) print "  differs: " id " " side }
  END { print "control 1 (source windows == trace fl/<id>.fa): " eq + 0 " of " n }' windows.fa
# control 2: each target window against the source window of the same copy and side
gawk '/^>/ { split(substr($0, 2), a, "|"); keep = (a[2] == "src"); if (keep) print; next } keep' windows.fa > src_windows.fa
gawk '/^>/ { split(substr($0, 2), a, "|"); keep = (a[2] != "src"); if (keep) print; next } keep' windows.fa > tgt_windows.fa
minimap2 -c -x map-hifi -t 32 -N 20 -p 0.5 src_windows.fa tgt_windows.fa 2> /dev/null | gawk -v NT=$(gawk "/^>/" tgt_windows.fa | wc -l) -F'\t' '
  { split($1, q, "|"); split($6, t, "|"); if (q[1] == t[1] && substr($1, length($1)) == substr($6, length($6)) && $5 == "+") {
      i = $10 / $11; if (!($1 in b) || i > b[$1]) { b[$1] = i; l[$1] = $9 - $8 } } }
  END { for (k in b) { n++; if (l[k] >= 350 && b[k] >= 0.85) g++ } print "control 2 (target window hits its source window, + strand, >= 350 bp, >= 85 %): " g + 0 " of " NT " target windows (" n + 0 " with any hit)" }'
echo "  target windows: $(gawk '/^>/' tgt_windows.fa | wc -l)"

# 3. flanks_too_far: window + 3 kb inward (clipped at the contig), target places and the source places of those copies
gawk -F'\t' -v OFS='\t' -v G="$RUN/tables/genomes.tsv" '
  BEGIN { while ((getline l < G) > 0) { split(l, a, "\t"); f = a[2] ".fai"
            while ((getline m < f) > 0) { split(m, b, "\t"); clen[a[1] SUBSEP b[1]] = b[2] }; close(f) } }
  function cl(x) { return x < 1 ? 1 : (x > L ? L : x) }
  NR == FNR { if ($2 == "flanks_too_far" && $12 == "ok") ftf[$1] = 1; next }
  ($1 in ftf) && $12 == "ok" { L = clen[$3 SUBSEP $4]
     if ($5 == "+") { print $1"|"$2"|"$3"_Lext", $3, $4":"cl($6)"-"cl($7+3000), "+"; print $1"|"$2"|"$3"_Rext", $3, $4":"cl($8-3000)"-"cl($9), "+" }
     else           { print $1"|"$2"|"$3"_Lext", $3, $4":"cl($6-3000)"-"cl($7), "-"; print $1"|"$2"|"$3"_Rext", $3, $4":"cl($8)"-"cl($9+3000), "-" } }' \
  places.tsv places.tsv > ext.tsv
: > ext.fa
for a in lat mex Flat Fmex; do
  gawk -F'\t' -v a=$a -v W="$W" '$2==a { k = ($4=="+") ? "p" : "m"; print $3 > (W "/reg_" k); print $1 > (W "/nm_" k) }' ext.tsv
  [ -s reg_p ] && samtools faidx "${GF[$a]}" -r reg_p | rename_fa nm_p >> ext.fa
  [ -s reg_m ] && samtools faidx "${GF[$a]}" -r reg_m -i | rename_fa nm_m >> ext.fa
  rm -f reg_p reg_m nm_p nm_m
done
echo "ext sequences: $(gawk '/^>/' ext.fa | wc -l)"

# 4. reads: one pass per read set; windows and ext sequences of that fish's assemblies; ext mapping through a fifo
sub_fa() { gawk -v A="$1" 'BEGIN { n = split(A, x, " "); for (i = 1; i <= n; i++) w[x[i]] = 1 }
                /^>/ { split(substr($0, 2), a, "|"); s = a[3]; sub(/_[A-Za-z]+$/, "", s); keep = (s in w) } keep' "$2"; }
run_reads() {   # $1 fish, $2 assemblies
  sub_fa "$2" windows.fa > "win_$1.fa"; sub_fa "$2" ext.fa > "ext_$1.fa"
  rm -f "fifo_$1"; mkfifo "fifo_$1"
  if [ -s "ext_$1.fa" ]; then minimap2 -c -x map-hifi -t 3 -N 20 -p 0.5 "ext_$1.fa" "fifo_$1" 2> "mmx_$1.log" | \
      gawk -F'\t' -v OFS='\t' '$10/$11 >= 0.90 { print $1, $2, $3, $4, $5, $6, $7, $8, $9, $10/$11 }' > "exthits_$1.tsv" &
  else cat "fifo_$1" > /dev/null & fi
  if [ "$MODE" = toy ]; then pigz -dc "${RD[$1]}" | gawk 'NR <= 400000'; else pigz -dc -p 3 "${RD[$1]}"; fi | tee "fifo_$1" | \
    minimap2 -c -x map-hifi -t 6 -N 20 -p 0.5 "win_$1.fa" - 2> "mm_$1.log" | \
    gawk -F'\t' -v OFS='\t' '($9-$8) >= 350 && $10/$11 >= 0.90 { print $1, $3, $4, $5, $6, $8, $9, $10/$11 }' > "hits_$1.tsv"
  wait
  echo "  reads $1: $(gawk '{n[$1]=1} END{print length(n)}' "hits_$1.tsv") reads with a window hit; ext hits $(wc -l < "exthits_$1.tsv")"
}
touch exthits_lat.tsv exthits_mex.tsv exthits_formosa.tsv
run_reads lat lat & p1=$!; run_reads mex mex & p2=$!; run_reads formosa "Flat Fmex" & p3=$!
wait $p1; wait $p2; wait $p3
for f in lat mex formosa; do [ -f "hits_$f.tsv" ] || { echo "FATAL: no hits for $f"; exit 1; }; gawk 'NR<=3' "mm_$f.log"; done

# 5. per read and window set: best hit per side, distance when both on one strand (as molly_hapwindows.sh)
cat hits_lat.tsv hits_mex.tsv hits_formosa.tsv | gawk -F'\t' -v OFS='\t' '
  { w = $5; side = substr(w, length(w)); set = substr(w, 1, length(w) - 2); k = $1 SUBSEP set SUBSEP side
    if (!(k in idn) || $8 > idn[k]) { idn[k] = $8; qs[k] = $2; qe[k] = $3; str[k] = $4; ts[k] = $6; te[k] = $7 }; seen[$1 SUBSEP set] = 1 }
  END { for (rs in seen) { split(rs, a, SUBSEP); r = a[1]; set = a[2]; kL = r SUBSEP set SUBSEP "L"; kR = r SUBSEP set SUBSEP "R"
          hasL = (kL in idn); hasR = (kR in idn)
          if (hasL && hasR && str[kL] == str[kR]) {
            iL = (str[kL] == "+") ? qe[kL] + (400 - te[kL]) : qs[kL] - (400 - te[kL])
            iR = (str[kR] == "+") ? qs[kR] - ts[kR] : qe[kR] + ts[kR]
            print set, "both", (str[kL] == "+") ? iR - iL : iL - iR, r }
          else if (hasL && hasR) print set, "strand_differ", "NA", r
          else print set, (hasL ? "L_only" : "R_only"), "NA", r } }' > per_read.tsv

# 6. per place: D, reads with both windows, fitting D, fitting a permuted D' (negative control), verdict
cat exthits_lat.tsv exthits_mex.tsv exthits_formosa.tsv | gawk -F'	' -v OFS='	' '($8 <= 10 && $9 >= $7 - 10) { n[$6]++ } END { for (k in n) print k, n[k] }' > ext_span.tsv
gawk -F'\t' -v OFS='\t' '
  function tol(x) { x = (x < 0) ? -x : x; return (x * 0.02 > 10) ? x * 0.02 : 10 }
  function ab(x) { return x < 0 ? -x : x }
  FILENAME == "places.tsv" { if ($12 != "ok") { oob[++no] = $0; next }; k = $1 "|" $2 "|" $3; D[k] = $10; G[k] = $11; o[++n] = k; next }
  FILENAME == "ext_span.tsv" { sp[$1] = $2; next }
  { if ($2 == "both") { d[$1] = d[$1] (d[$1] == "" ? "" : ",") $3; nb[$1]++ } else if ($2 == "L_only") nl[$1]++; else if ($2 == "R_only") nr[$1]++; else nx[$1]++ }
  END { print "id", "role", "asm", "D", "gap", "reads_both", "fit_D", "fit_Dperm", "Dperm", "L_only", "R_only", "strand_differ", "verdict", "Lext_span", "Rext_span", "distances"
        for (i = 1; i <= n; i++) { k = o[i]; split(k, z, "|")
          for (j = 1; j < n; j++) { q = o[(i + j - 1) % n + 1]; if (ab(D[q] - D[k]) > 3 * tol(D[k])) break }; P = D[q]
          m = split(d[k], v, ","); asort(v); f = 0; fp = 0; s = ""
          for (j = 1; j <= m; j++) { s = s (j > 1 ? "," : "") v[j]; if (ab(v[j] - D[k]) <= tol(D[k])) f++; if (ab(v[j] - P) <= tol(P)) fp++ }
          vd = (f >= 2) ? "supported" : (m < 2 ? "few_reads" : (f == 1 ? "NOT_SUPPORTED_one_read" : "NOT_SUPPORTED_no_read"))
          print z[1], z[2], z[3], D[k], G[k], m, f, fp, P, nl[k] + 0, nr[k] + 0, nx[k] + 0, vd, \
                ((k "_Lext") in sp ? sp[k "_Lext"] : "NA"), ((k "_Rext") in sp ? sp[k "_Rext"] : "NA"), s }
        for (i = 1; i <= no; i++) { split(oob[i], z, "\t"); print z[1], z[2], z[3], z[10], z[11], 0, 0, 0, "NA", 0, 0, 0, "window_off_contig", "NA", "NA", "" } }' \
  places.tsv ext_span.tsv per_read.tsv > place_summary.tsv

# 7. tables: per role (status), verdict counts; permuted-D control; flanks_too_far split by gap sign
gawk -F'\t' 'NR > 1 { r = $2; if (r == "flanks_too_far") r = r ($5 > 50000 ? "_gap>50kb" : "_gap<-50")
    n[r]++; v[r, $13]++; if ($8 >= 2) perm[r]++; R[r] = 1 }
  END { printf "%-26s %7s %10s %15s %15s %10s %18s %22s\n", "role", "places", "supported", "NOT_SUPP_1read", "NOT_SUPP_0read", "few_reads", "window_off_contig", "perm_D_supported(ctl)"
        for (r in R) printf "%-26s %7d %10d %15d %15d %10d %18d %22d\n", r, n[r], v[r, "supported"], v[r, "NOT_SUPPORTED_one_read"], v[r, "NOT_SUPPORTED_no_read"], v[r, "few_reads"], v[r, "window_off_contig"], perm[r] }' place_summary.tsv | tee verdict_table.txt
echo "NOT_SUPPORTED places (first 40):"; gawk -F'\t' '$13 ~ /NOT_SUPPORTED/' place_summary.tsv | gawk 'NR <= 40' | cut -c1-250
echo RC2A_DONE
