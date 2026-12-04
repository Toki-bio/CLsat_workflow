#!/bin/bash
#SBATCH -J wga_cls -c 16 --mem=16G -t 6:00:00 -o /scratch/sk4386/molly_final/s22/wga/logs/cls.%j.out
# molly_wga_classify.sh - call every copy of REF and QRY at its WGA-projected place in the other assembly.
# Usage: sbatch molly_wga_classify.sh <REF> <QRY> <pair.paf> <out_dir>
# Output <out_dir>/wga_status.tsv (header): id src tgt status gap clsat_bp tcontig a1 a2 strand
#   blkL blkR mqL mqR dsrcL dsrcR dtgtL dtgtR    (blk = alignment block length, d = number of alignment records covering
#   the flanking base on the source side / its projection on the target side; one-to-one = all four depths 1)
# Status: unaligned (a flanking base not in any alignment), multi (a depth > 1), split (ends on different contigs or
#   strands), too_far (gap outside -50..50000, as the trace), present / empty / other_sequence (as outside_trace.sh).
set -euo pipefail
trap 'echo "ERR line $LINENO: $BASH_COMMAND" >&2' ERR
W=/scratch/sk4386/molly_final/s22/wga; S=$W/scripts
cd "$W" || exit 1
export PATH=/scratch/sk4386/envs/satwf/bin:/home/sk4386/.conda/envs/bioinfo/bin:/scratch/sk4386/envs/molly/bin:$PATH
export LC_ALL=C TMPDIR=/scratch/sk4386/molly_final/s22/tmp
REF=$1; QRY=$2; PAF=$3; O=$4; mkdir -p "$O"
G=/scratch/sk4386/molly_final/run_loci_s22/tables/genomes.tsv
TI=/scratch/sk4386/molly_final/run_loci_s22/outside/trace_in.tsv
echo "start $(date) $REF $QRY $PAF"
# 1. flanking bases: L = start1-1 (0-based start1-2), R = end+1 (0-based end)
gawk -F'\t' -v OFS='\t' -v a="$REF" -v b="$QRY" '$2==a || $2==b { if ($4-2 >= 0) print $1,$2,$3,$4-2,"L",$6; print $1,$2,$3,$5,"R",$6 }' "$TI" > "$O/points.tsv"
# 2. projection through the CIGAR
gawk -v REF="$REF" -v QRY="$QRY" -f "$S/molly_wga_project.awk" "$O/points.tsv" "$PAF" > "$O/proj_all.tsv"
# 3. per flanking base: the record with the longest block; source-side depth = number of records
gawk -F'\t' -v OFS='\t' '{ k=$1 SUBSEP $4; d[k]++; if (!(k in b) || $10+0 > b[k]) { b[k]=$10+0; L[k]=$0 } } END { for (k in L) print L[k], d[k] }' \
  "$O/proj_all.tsv" > "$O/proj_best.tsv"
# 4. target-side depth at each projected base (records covering it on the other side of the PAF)
gawk -F'\t' -v OFS='\t' -v REF="$REF" '
  FNR==NR { k=$7; n[k]++; R[k,n[k]]=FNR; pos[FNR]=$8+0; side[FNR]=($3==REF)?"t":"q"; line[FNR]=$0; next }
  { for (s=0; s<2; s++) { c = s ? $6 : $1; a = s ? $8+0 : $3+0; e = s ? $9+0 : $4+0; sd = s ? "t" : "q"
      for (j=1; j<=n[c]; j++) { r=R[c,j]; if (side[r]==sd && pos[r]>=a && pos[r]<e) dt[r]++ } } }
  END { for (r in line) print line[r], dt[r]+0 }' "$O/proj_best.tsv" "$PAF" > "$O/proj_depth.tsv"
# 5. per copy: combine the two ends (rows for every copy of REF and QRY, also when unaligned)
gawk -F'\t' -v OFS='\t' -v a="$REF" -v b="$QRY" '
  FNR==NR { k=$1 SUBSEP $4; P[k]=$0; next }
  $2==a || $2==b {
    id=$1; src=$2; tgt=(src==a)?b:a; fam=$6
    hl=((id SUBSEP "L") in P); hr=((id SUBSEP "R") in P)
    if (!hl || !hr) { print id,src,tgt,"unaligned","NA",0,"NA","NA","NA","NA","NA","NA","NA","NA","NA","NA","NA","NA",fam; next }
    split(P[id SUBSEP "L"],x,"\t"); split(P[id SUBSEP "R"],y,"\t")
    st="NA"; gap="NA"; c="NA"; a1="NA"; a2="NA"
    if (x[13]>1 || y[13]>1 || x[14]>1 || y[14]>1) st="multi"
    else if (x[7]!=y[7] || x[9]!=y[9]) st="split"
    else { pL=x[8]+1; pR=y[8]+1; c=x[7]
      if (x[9]=="+") { gap=pR-pL-1; a1=pL+1; a2=pR-1 } else { gap=pL-pR-1; a1=pR+1; a2=pL-1 }
      st = (gap < -50 || gap > 50000) ? "too_far" : (gap > 0 ? "test" : "empty") }
    print id,src,tgt,st,gap,0,c,a1,a2,x[9],x[10],y[10],x[11],y[11],x[13],y[13],x[14],y[14],fam }' "$O/proj_depth.tsv" "$TI" > "$O/pre.tsv"
# 6. family test on every region with gap > 0 (same command as outside_trace.sh)
gawk -F'\t' -v OFS='\t' 'FNR==NR { f[$1]=$2; next } $4=="test" { print $1"."$3, f[$3], $7, $8, $9, $19 }' "$G" "$O/pre.tsv" > "$O/famtest_in.tsv"
xargs -P 8 -L 1 bash "$S/molly_wga_famtest.sh" < "$O/famtest_in.tsv" > "$O/famtest_out.tsv"
test "$(gawk 'END{print NR}' "$O/famtest_in.tsv")" -eq "$(gawk 'END{print NR}' "$O/famtest_out.tsv")"
# 7. final status
gawk -F'\t' -v OFS='\t' 'FNR==NR { bp[$1]=$2; next }
  FNR==1 { print "id","src","tgt","status","gap","clsat_bp","tcontig","a1","a2","strand","blkL","blkR","mqL","mqR","dsrcL","dsrcR","dtgtL","dtgtR" }
  { if ($4=="test") { k=$1"."$3; if (!(k in bp)) { print "no famtest for " k > "/dev/stderr"; exit 1 }
      $6=bp[k]; $4 = (bp[k] > 0) ? "present" : ($5 <= 50 ? "empty" : "other_sequence") }
    NF=18; print }' "$O/famtest_out.tsv" "$O/pre.tsv" > "$O/wga_status.tsv"
gawk -F'\t' 'NR>1 { n[$2" -> "$3" "$4]++ } END { for (k in n) print k, n[k] }' "$O/wga_status.tsv" | sort
echo "end $(date)"
