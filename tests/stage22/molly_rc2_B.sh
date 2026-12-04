#!/bin/bash
#SBATCH -J molly_rc2B -c 32 --mem=64G -t 04:00:00 -o /scratch/sk4386/molly_final/s22/readcheck2/molly_rc2B.%j.out
# =============================================================================
# Molly stage-22 trace, read check part B (2026-12-04): one_flank_only and flanks_disagree rows.
# NOTES (think first)
#  Question: is the missing / disagreeing flank a real difference between the fish, or an assembly artefact
#    (contig end, collapse, misjoin)?
#  Data: as part A (status/flanks_used/trace_in, genomes.tsv, three HiFi read sets; formosa reads = Flat + Fmex).
#  Test, one_flank_only (all rows, not a sample: the read pass costs the same):
#   (i)  contig end: the missing flank would lie beyond the target contig end: the found flank's projected place pX
#        is within need = len + d_missing + 400 + 1000 bp of the contig end in the copy's direction.
#   (ii) other rows, three measurements:
#        S0 assembly: the SOURCE window of the missing side (single-copy in the source) against the target assembly
#           stretch "span" = found window + need bp in the copy's direction (cut from the target): full hit
#           (>= 350 bp, >= 90 %) or partial (>= 100 bp)?  -> the flank is in the assembly, the trace missed it.
#        S1 reads: reads of the target's fish carrying the found window (cut from the TARGET) and the source window of
#           the missing side (cross-species, the only sequence there is for it), same strand, right order.
#        S2 reads: reads of the target's fish spanning the whole span (ts <= 10, te >= len-10, identity >= 0.90):
#           the assembly is supported where the missing flank would be.
#      categories: contig_end; untestable_long (len + dL + dR > 18 kb, beyond most reads); nonunique (no source window
#        on the missing side: only S2); flank_in_assembly (S0 full); then S1 >= 2 and S2 < 2 -> ASSEMBLY_ARTEFACT;
#        S1 >= 2 and S2 >= 2 -> both_arrangements (two alleles / the other formosa haplotype); S1 < 2 and S2 >= 2 ->
#        real_difference (reads agree with the assembly, none carries the source flank); else untestable_low_reads.
#   flanks_disagree: the two target windows (each cut at its own projected place, oriented as the source) in one
#     read (LR) -> the flanks are adjacent in the fish; spans from each flank (S2L, S2R); contig-end flag per flank.
#  Controls: ctl = 300 present rows (every k-th of those with len + dL + dR and D_tgt <= 12 kb), one flank treated
#    as missing (alternating L/R): expected S0 full, S1 >= 2 at D_tgt, S2 >= 2; S1 rate = sensitivity of the
#    cross-species window.  neg = the same found windows paired with the source window of ANOTHER control copy:
#    expected S0 none and S1 0.
#  Would prove me wrong: ctl rows failing S1/S2 often (test insensitive), neg rows giving S1 (test not specific).
# Usage: sbatch molly_rc2_B.sh [toy]   (toy: 4 rows per kind, first 100,000 reads)
# =============================================================================
set -euo pipefail
trap 'echo "ERR line $LINENO: $BASH_COMMAND" >&2' ERR
MODE=${1:-full}
M=/scratch/sk4386/molly_final; RUN=$M/run_loci_s22; O=$RUN/outside; T=$O/trace
W=$M/s22/readcheck2/B_$MODE; R=/scratch/sk4386/molly_asm/reads
export PATH=/scratch/sk4386/envs/satwf/bin:/home/sk4386/.conda/envs/bioinfo/bin:/scratch/sk4386/envs/molly/bin:$PATH LC_ALL=C
export TMPDIR=$M/s22/tmp; mkdir -p "$TMPDIR"
rm -rf -- "$W"; mkdir -p "$W"; cd "$W" || exit 1
for t in minimap2 samtools gawk pigz; do command -v $t > /dev/null || { echo "$t not in PATH"; exit 1; }; done
echo "node $(hostname); minimap2 $(minimap2 --version); mode $MODE"
declare -A GF; while IFS=$'\t' read -r c g; do GF[$c]=$g; done < "$RUN/tables/genomes.tsv"
declare -A RD=( [lat]=$R/latipinna.SRR36676996.fastq.gz [mex]=$R/mexicana.SRR36680757.fastq.gz [formosa]=$R/formosa.SRR36680768.fastq.gz )

# 1. rows.tsv: key kind id src tgt fish reason len dL dR Dsrc Dtgt flag otherhap   and   seqs.tsv: name asm region strand file fish
#    file: win (read mapping, paired by set), span (read mapping, spanning), s0 (source window vs span)
gawk -F'\t' -v OFS='\t' -v mode=$MODE -v G="$RUN/tables/genomes.tsv" -v W="$W" '
  BEGIN { while ((getline l < G) > 0) { split(l, a, "\t"); f = a[2] ".fai"
            while ((getline m < f) > 0) { split(m, b, "\t"); clen[a[1] SUBSEP b[1]] = b[2] }; close(f) }
          FI["lat"] = "lat"; FI["mex"] = "mex"; FI["Flat"] = "formosa"; FI["Fmex"] = "formosa"; OH["Flat"] = "Fmex"; OH["Fmex"] = "Flat"
          SQ = W "/seqs.tsv"; RW = W "/rows.tsv"; ncut = 0 }
  FILENAME ~ /flanks_used/ { split($2,a,"="); split($3,b,"="); dL[$1]=a[2]; dR[$1]=b[2]; next }
  FILENAME ~ /trace_in/    { src[$1]=$2; c[$1]=$3; s[$1]=$4; e[$1]=$5; next }
  { st8[$1 SUBSEP $5] = $8 }
  $8 == "one_flank_only" || $8 == "flanks_disagree" { if (mode == "toy" && nt[$8]++ >= 4) next; R[++nr] = $0; next }
  $8 == "present" { if (len_ok($1) && $9 + dL[$1] + dR[$1] <= 12000) P[++np] = $0; next }
  function len_ok(id) { return e[id] - s[id] + 1 + dL[id] + dR[id] <= 12000 }
  # cut: queue one sequence (target windows oriented as the source: strand - = reverse complement); 0 when off contig
  function cutc(name, asm, ctg, a, b, str, file, fish,   L) { L = clen[asm SUBSEP ctg]; if (a < 1) a = 1; if (b > L) b = L; return cut(name, asm, ctg, a, b, str, file, fish) }
  # long stretch for S0 only: the span + 15 kb more toward the copy (clipped at the contig end)
  function lspan(name, X, asm, ctg, p, str, d, need, fish) { need += 15000
      if (X == "L") return (str == "+") ? cutc(name, asm, ctg, p-d-399, p+need, "+", "s0span", fish) : cutc(name, asm, ctg, p-need, p+d+399, "-", "s0span", fish)
      else          return (str == "+") ? cutc(name, asm, ctg, p-need, p+d+399, "+", "s0span", fish) : cutc(name, asm, ctg, p-d-399, p+need, "-", "s0span", fish) }
  function cut(name, asm, ctg, a, b, str, file, fish) { if (a < 1 || b > clen[asm SUBSEP ctg] || b < a) return 0
      print name, asm, ctg ":" a "-" b, str, file, fish > SQ; return 1 }
  # window of the found side X in the target: X = L or R, p = projected copy end, d = window distance
  function twin(name, X, asm, ctg, p, str, d, fish) {
      if (X == "L") return (str == "+") ? cut(name, asm, ctg, p-d-399, p-d, "+", "win", fish) : cut(name, asm, ctg, p+d, p+d+399, "-", "win", fish)
      else          return (str == "+") ? cut(name, asm, ctg, p+d, p+d+399, "+", "win", fish) : cut(name, asm, ctg, p-d-399, p-d, "-", "win", fish) }
  function swin(name, Y, id, file, fish) {   # source window of side Y
      if (Y == "L") return cut(name, src[id], c[id], s[id]-dL[id]-400, s[id]-1-dL[id], "+", file, fish)
      else          return cut(name, src[id], c[id], e[id]+1+dR[id], e[id]+dR[id]+400, "+", file, fish) }
  # span from the found side X: its window + need bp toward the copy; returns 1 cut, 0 off contig (= contig end)
  function span(name, X, asm, ctg, p, str, d, need, fish) {
      if (X == "L") return (str == "+") ? cut(name, asm, ctg, p-d-399, p+need, "+", "span", fish) : cut(name, asm, ctg, p-need, p+d+399, "-", "span", fish)
      else          return (str == "+") ? cut(name, asm, ctg, p-need, p+d+399, "+", "span", fish) : cut(name, asm, ctg, p-d-399, p+need, "-", "span", fish) }
  function oneflank(kind, row, Ysrc_id,   x, id, t, fish, X, Y, h, reason, n, dX, dY, need, k, flag, Ls) {
      split(row, x, "\t"); id = x[1]; t = x[5]; fish = FI[t]
      if (x[6] ~ /:.*:/ && (kind != "ctl" && kind != "neg" || ctr % 2 == 0)) { X = "L"; Y = "R"; h = x[6]; reason = x[7]; dX = dL[id]; dY = dR[id] }
      else { X = "R"; Y = "L"; h = x[7]; reason = x[6]; dX = dR[id]; dY = dL[id] }
      if (kind == "ctl" || kind == "neg") reason = kind
      split(h, q, ":"); n = e[id] - s[id] + 1; need = n + dY + 400 + 1000; k = id "|" t "|" kind
      Ls = n + dL[id] + dR[id]
      if (Ls > 18000) flag = "untestable_long"
      else if (!span(k "|span", X, t, q[1], q[2], q[3], dX, need, fish)) flag = "contig_end"
      else { flag = "ok"
        if (!twin(k "|S1_" X, X, t, q[1], q[2], q[3], dX, fish)) flag = "window_off_contig"
        else if (reason != "nonunique") { swin(k "|S1_" Y, Y, Ysrc_id, "win", fish); swin(k "|S0_" Y, Y, Ysrc_id, "s0", fish); lspan(k "|s0span", X, t, q[1], q[2], q[3], dX, need, fish) } }
      oh = (t in OH) ? (src[id] == OH[t] ? "src" : st8[id SUBSEP OH[t]]) : "-"
      print k, kind, id, src[id], t, fish, X "_found:" reason, n, dL[id], dR[id], Ls, (kind == "ctl" || kind == "neg") ? x[9] + dL[id] + dR[id] : "NA", flag, oh > RW }
  END {
    for (i = 1; i <= nr; i++) { split(R[i], x, "\t")
      if (x[8] == "one_flank_only") { oneflank("ofo", R[i], x[1]); continue }
      # flanks_disagree: both target windows (own contig, own strand), spans from each, source windows vs spans
      id = x[1]; t = x[5]; fish = FI[t]; k = id "|" t "|dis"; n = e[id] - s[id] + 1; split(x[6], a, ":"); split(x[7], b, ":")
      Ls = n + dL[id] + dR[id]; fl = ""
      okL = twin(k "|LR_L", "L", t, a[1], a[2], a[3], dL[id], fish); okR = twin(k "|LR_R", "R", t, b[1], b[2], b[3], dR[id], fish)
      if (Ls > 18000) fl = "untestable_long"
      else { eL = !span(k "|spanL", "L", t, a[1], a[2], a[3], dL[id], n + dR[id] + 1400, fish)
             eR = !span(k "|spanR", "R", t, b[1], b[2], b[3], dR[id], n + dL[id] + 1400, fish)
             fl = (eL ? "L_contig_end" : "L_ok") "," (eR ? "R_contig_end" : "R_ok")
             if (!eL) { swin(k "|S0L_R", "R", id, "s0", fish); lspan(k "|s0spanL", "L", t, a[1], a[2], a[3], dL[id], n + dR[id] + 1400, fish) }; if (!eR) { swin(k "|S0R_L", "L", id, "s0", fish); lspan(k "|s0spanR", "R", t, b[1], b[2], b[3], dR[id], n + dL[id] + 1400, fish) } }
      oh = (t in OH) ? (src[id] == OH[t] ? "src" : st8[id SUBSEP OH[t]]) : "-"
      print k, "dis", id, src[id], t, fish, (a[1] == b[1] ? "same_contig_strands_" a[3] b[3] : "diff_contigs"), n, dL[id], dR[id], Ls, "NA", fl (okL && okR ? "" : ",window_off_contig"), oh > RW }
    # controls: every k-th eligible present row; neg pairs the found window with the next control copy source window
    nc = (mode == "toy") ? 4 : 300; kk = int(np / nc); if (kk < 1) kk = 1
    for (i = 1; i <= np && ctr < nc; i += kk) { C[++ctr] = P[i] }
    for (ctr = 1; ctr <= length(C); ctr++) { split(C[ctr], x, "\t"); oneflank("ctl", C[ctr], x[1]) }
    m = length(C); for (ctr = 1; ctr <= m; ctr++) { split(C[ctr % m + 1], y, "\t"); oneflank("neg", C[ctr], y[1]) } }' \
  "$T/flanks_used.tsv" "$O/trace_in.tsv" "$T/status.tsv"
echo "rows: $(gawk -F'\t' '{n[$2" "$13]++} END{for(k in n) printf "%s=%d  ", k, n[k]}' rows.tsv)"
echo "sequences: $(gawk -F'\t' '{n[$5]++} END{for(k in n) printf "%s=%d  ", k, n[k]}' seqs.tsv)"

# 2. extract (one samtools faidx per assembly and strand), rename by order
rename_fa() { gawk 'NR==FNR { nm[NR] = $0; next } /^>/ { k++; if (k > 1) print sq; print ">" nm[k]; sq = ""; next } { sq = sq $0 } END { if (k) print sq }' "$1" -; }
: > all.fa
for a in lat mex Flat Fmex; do
  gawk -F'\t' -v a=$a -v W="$W" '$2==a { k = ($4=="+") ? "p" : "m"; print $3 > (W "/reg_" k); print $1 > (W "/nm_" k) }' seqs.tsv
  [ -s reg_p ] && samtools faidx "${GF[$a]}" -r reg_p | rename_fa nm_p >> all.fa
  [ -s reg_m ] && samtools faidx "${GF[$a]}" -r reg_m -i | rename_fa nm_m >> all.fa
  rm -f reg_p reg_m nm_p nm_m
done
gawk -F'\t' 'NR==FNR { L = split($3, z, "[:-]"); want[$1] = z[L] - z[L-1] + 1; next } /^>/ { nm = substr($0, 2); next }
  { n++; if (length($0) != want[nm]) { print "FATAL: length " nm " " length($0) " != " want[nm]; bad = 1 } } END { print "extracted: " n; exit bad }' seqs.tsv all.fa
pick() { gawk -F'\t' -v f="$1" -v fi="$2" 'NR==FNR { if ($5 == f && (fi == "" || $6 == fi)) w[$1] = 1; next } /^>/ { keep = (substr($0, 2) in w) } keep' seqs.tsv all.fa; }

# 3. S0: source window of the missing side against the target span of the same row (assembly only)
pick s0span "" > s0span.fa; pick s0 "" > s0.fa
minimap2 -c -x map-hifi -t 32 -N 50 -p 0.3 s0span.fa s0.fa 2> /dev/null | gawk -F'\t' -v OFS='\t' '
  { q = $1; sub(/\|S0[LR]?_[LR]$/, "", q); t = $6; sub(/\|s0span[LR]?$/, "", t); if (q != t) next
    # dis rows: S0L_R goes with s0spanL, S0R_L with s0spanR
    if ($1 ~ /\|S0L_R$/ && $6 !~ /\|s0spanL$/) next; if ($1 ~ /\|S0R_L$/ && $6 !~ /\|s0spanR$/) next
    l = $9 - $8; i = $10 / $11; v = (l >= 350 && i >= 0.90) ? 2 : (l >= 100 ? 1 : 0); if (v > best[$1]) best[$1] = v }
  END { for (k in best) print k, (best[k] == 2 ? "full" : "partial") }' > s0.tsv
echo "S0 hits: $(gawk -F'\t' '{n[$2]++} END{for(k in n) printf "%s=%d  ", k, n[k]}' s0.tsv)"

# 4. reads: one pass per read set; windows (paired) and spans (through a fifo)
run_reads() {   # $1 fish
  pick win "$1" > "win_$1.fa"; pick span "$1" > "span_$1.fa"
  rm -f "fifo_$1"; mkfifo "fifo_$1"
  if [ -s "span_$1.fa" ]; then minimap2 -c -x map-hifi -t 4 -N 20 -p 0.5 "span_$1.fa" "fifo_$1" 2> "mms_$1.log" | \
      gawk -F'\t' -v OFS='\t' '$10/$11 >= 0.90 { print $1, $2, $3, $4, $5, $6, $7, $8, $9, $10/$11 }' > "spanhits_$1.tsv" &
  else : > "spanhits_$1.tsv"; cat "fifo_$1" > /dev/null & fi
  if [ "$MODE" = toy ]; then pigz -dc "${RD[$1]}" | gawk 'NR <= 400000'; else pigz -dc -p 3 "${RD[$1]}"; fi | tee "fifo_$1" | \
    minimap2 -c -x map-hifi -t 5 -N 20 -p 0.5 "win_$1.fa" - 2> "mm_$1.log" | \
    gawk -F'\t' -v OFS='\t' '($9-$8) >= 350 && $10/$11 >= 0.90 { print $1, $3, $4, $5, $6, $8, $9, $10/$11 }' > "hits_$1.tsv"
  wait
  echo "  reads $1: $(gawk '{n[$1]=1} END{print length(n)}' "hits_$1.tsv") reads with a window hit; span hits $(wc -l < "spanhits_$1.tsv")"
}
run_reads lat & p1=$!; run_reads mex & p2=$!; run_reads formosa & p3=$!
wait $p1; wait $p2; wait $p3
for f in lat mex formosa; do [ -f "hits_$f.tsv" ] || { echo "FATAL: no hits for $f"; exit 1; }; done

# 5. pairs per read and set (as molly_hapwindows.sh); spanning reads per span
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
cat spanhits_lat.tsv spanhits_mex.tsv spanhits_formosa.tsv | gawk -F'\t' -v OFS='\t' '($8 <= 10 && $9 >= $7 - 10) { n[$6]++ } END { for (k in n) print k, n[k] }' > span_reads.tsv

# 6. per row: S0, S1 (reads both, fitting Dsrc / Dtgt, distances), found-window reads, S2, category
gawk -F'\t' -v OFS='\t' '
  function tol(x) { x = (x < 0) ? -x : x; return (x * 0.02 > 10) ? x * 0.02 : 10 }
  function ab(x) { return x < 0 ? -x : x }
  FILENAME == "s0.tsv"         { s0[$1] = $2; next }
  FILENAME == "span_reads.tsv" { sp[$1] = $2; next }
  FILENAME == "per_read.tsv"   { if ($2 == "both") { d[$1] = d[$1] (d[$1] == "" ? "" : ",") $3; nb[$1]++ } else if ($2 == "L_only") nl[$1]++; else if ($2 == "R_only") nr[$1]++; next }
  { k = $1; kind = $2; flag = $13
    if (kind == "dis") { set = k "|LR"; s0x = (k "|S0L_R" in s0 ? s0[k "|S0L_R"] : "none") "/" (k "|S0R_L" in s0 ? s0[k "|S0R_L"] : "none")
        S2 = (k "|spanL" in sp ? sp[k "|spanL"] : 0) "/" (k "|spanR" in sp ? sp[k "|spanR"] : 0); split(S2, z, "/") }
    else { set = k "|S1"; Y = (substr($7, 1, 1) == "L") ? "R" : "L"; s0x = (k "|S0_" Y in s0) ? s0[k "|S0_" Y] : "none"; S2 = (k "|span" in sp) ? sp[k "|span"] : 0 }
    m = split(d[set], v, ","); asort(v); fs = 0; ft = 0; s = ""
    for (j = 1; j <= m; j++) { s = s (j > 1 ? "," : "") v[j]; if (ab(v[j] - $11) <= tol($11)) fs++; if ($12 != "NA" && ab(v[j] - $12) <= tol($12)) ft++ }
    found = (kind == "dis") ? (nl[set] + 0) "/" (nr[set] + 0) : ((substr($7, 1, 1) == "L") ? nl[set] + nb[set] : nr[set] + nb[set])
    if (kind == "dis") {
      if (flag ~ /untestable_long/) cat = "untestable_long"
      else if (m >= 2 && $6 == "formosa" && $14 ~ /^(src|present|empty|other_sequence)$/) cat = "joined_reads_may_be_other_formosa_hap"
      else if (m >= 2 && (z[1] < 2 || z[2] < 2)) cat = "ASSEMBLY_ARTEFACT"
      else if (m >= 2) cat = "both_arrangements"
      else if (z[1] >= 2 && z[2] >= 2) cat = "real_difference"
      else if (flag ~ /contig_end/) cat = "contig_end"
      else cat = "untestable_low_reads" }
    else {
      if (flag != "ok") cat = flag
      else if ($7 ~ /nonunique/) cat = (S2 >= 2) ? "nonunique_assembly_supported" : "nonunique_untestable"
      else if (s0x == "full") cat = "flank_in_assembly"
      else if (m >= 2 && $6 == "formosa" && $14 ~ /^(src|present|empty|other_sequence)$/) cat = "S1_reads_may_be_other_formosa_hap"
      else if (m >= 2 && S2 < 2) cat = "ASSEMBLY_ARTEFACT"
      else if (m >= 2) cat = "both_arrangements"
      else if (S2 >= 2) cat = "real_difference"
      else cat = "untestable_low_reads" }
    print $0, s0x, found, m, fs, ft, S2, cat, s }' s0.tsv span_reads.tsv per_read.tsv rows.tsv > row_summary.tsv
printf 'key\tkind\tid\tsrc\ttgt\tfish\treason\tlen\tdL\tdR\tDsrc\tDtgt\tflag\totherhap_status\tS0\tfound_window_reads\tS1_reads\tS1_fit_Dsrc\tS1_fit_Dtgt\tS2_span_reads\tcategory\tS1_distances\n' | cat - row_summary.tsv > row_summary_h.tsv

# 7. tables
echo "== category by kind"; gawk -F'\t' '{ n[$2 "\t" $21]++ } END { for (k in n) print k "\t" n[k] }' row_summary.tsv | sort | tee cat_table.txt
echo "== one_flank_only: category by missing-side reason"; gawk -F'\t' '$2 == "ofo" { split($7, r, ":"); n[r[2] "\t" $21]++ } END { for (k in n) print k "\t" n[k] }' row_summary.tsv | sort | tee cat_by_reason.txt
echo "== controls: S0 full, S1 >= 2 reads, S1 >= 2 at D_tgt, S2 >= 2"
gawk -F'\t' '$2 == "ctl" || $2 == "neg" { n[$2]++; if ($15 == "full") a[$2]++; if ($17 >= 2) b[$2]++; if ($19 >= 2) c[$2]++; if ($20 >= 2) d[$2]++ }
  END { for (k in n) printf "%s rows %d  S0_full %d  S1>=2 %d  S1_fitDtgt>=2 %d  S2>=2 %d\n", k, n[k], a[k], b[k], c[k], d[k] }' row_summary.tsv | tee control_table.txt
echo RC2B_DONE
