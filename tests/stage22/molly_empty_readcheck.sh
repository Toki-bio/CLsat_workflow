#!/bin/bash
#SBATCH -J molly_rc -c 32 --mem=64G -t 08:00:00 -o /scratch/sk4386/molly_final/s22/readcheck/molly_rc.%j.out
# Molly stage-22 "empty" trace rows: shorter array or absent copy, and is the length difference in the HiFi reads?
# (owner 2026-12-04 "yes. and how about check in reads?"). Frame: the two 400-bp single-copy windows the trace used
# for each copy (outside_trace.sh lines 53-54: L = start-dL-400 .. start-1-dL, R = end+1+dR .. end+dR+400).
#   D_src = bases between the windows in the source assembly = len + dL + dR
#   D_tgt = bases between the windows' hits in the target  = gap + dL + dR (gap from status.tsv)
#   a. family bp (ssearch36 doubled family consensus, >= 60 bits, as the trace) between the windows, source and target
#   b. reads: minimap2 -c -x map-hifi, windows as reference, each read set as query; a read carrying the L and R window
#      of a copy (>= 350 of 400 bp, >= 90 % identity (95 % lost cross-species reads: window hits in the other species are 95-97 %), same strand, right order) gives one distance between windows
# Rows: every empty row + controls = present rows with gap == len (same array length in source and target; known
# answer: every fish's reads give D_src == D_tgt).
# Usage: sbatch molly_empty_readcheck.sh [toy]   (toy: 3 empty + 3 control rows, first 100,000 formosa reads only)
set -euo pipefail
trap 'echo "ERR line $LINENO" >&2' ERR
MODE=${1:-full}
M=/scratch/sk4386/molly_final; RUN=$M/run_loci_s22; O=$RUN/outside; T=$O/trace; Q=$O/q
W=$M/s22/readcheck/$MODE; R=/scratch/sk4386/molly_asm/reads
export PATH=/scratch/sk4386/envs/satwf/bin:/home/sk4386/.conda/envs/bioinfo/bin:/scratch/sk4386/envs/molly/bin:$PATH LC_ALL=C
export TMPDIR=$M/s22/tmp; mkdir -p "$TMPDIR"
rm -rf -- "$W"; mkdir -p "$W"; cd "$W" || exit 1
for t in minimap2 samtools ssearch36 gawk pigz; do command -v $t > /dev/null || { echo "$t not in PATH"; exit 1; }; done
echo "node $(hostname); minimap2 $(minimap2 --version)"
declare -A GF; while IFS=$'\t' read -r c g; do GF[$c]=$g; done < "$RUN/tables/genomes.tsv"
declare -A RD=( [lat]=$R/latipinna.SRR36676996.fastq.gz [mex]=$R/mexicana.SRR36680757.fastq.gz [Flat]=$R/formosa.SRR36680768.fastq.gz [Fmex]=$R/formosa.SRR36680768.fastq.gz )

# 1. rows: id src fam len tgt status gap dL dR contig s e strand pL pR   (from status, flanks_used, trace_in)
gawk -F'\t' -v OFS='\t' '
  FILENAME ~ /flanks_used/ { split($2,a,"="); split($3,b,"="); dL[$1]=a[2]; dR[$1]=b[2]; next }
  FILENAME ~ /trace_in/    { c[$1]=$3; s[$1]=$4; e[$1]=$5; fam[$1]=$6; next }
  { kind = "other"                                   # every row with both flanks placed (numeric gap) is kept
    if ($9 == "NA") next
    if ($8 == "empty") kind = "empty"
    else if ($8 == "present" && $9 == $4 && fam[$1] ~ /^MG(18|14|08)$/) kind = "control"
    split($6, x, ":"); split($7, y, ":")
    print kind, $1, $2, fam[$1], $4, $5, $8, $9, dL[$1], dR[$1], c[$1], s[$1], e[$1], x[1], x[3], x[2], y[2] }' \
  "$T/flanks_used.tsv" "$O/trace_in.tsv" "$T/status.tsv" > all_rows.tsv
# controls: every k-th of the eligible rows, 40 in total; toy: 3 + 3 (the 3 empty rows read by eye first)
# copies: every copy with an empty row ("empty"); controls = copies with a present row of the same length and no
# empty row ("control"); then ALL rows of the chosen copies with both flanks placed, so each copy has its window
# distance in every assembly where the trace placed it (formosa reads come from Flat and Fmex)
if [ "$MODE" = toy ]; then
  gawk -F'\t' '$1=="empty" && ($2=="SFlat00587" || $2=="SFmex00072" || $2=="Smex00360") && !s[$2]++ {print $2 "\tempty"}' all_rows.tsv > ids.tsv
  gawk -F'\t' 'NR==FNR && $1=="empty"{x[$2]=1; next} NR!=FNR && $1=="control" && !($2 in x) && !s[$2]++ && c++ < 3 {print $2 "\tcontrol"}' all_rows.tsv all_rows.tsv >> ids.tsv
else
  gawk -F'\t' '$1=="empty" && !s[$2]++ {print $2 "\tempty"}' all_rows.tsv > ids.tsv
  gawk -F'\t' 'NR==FNR && $1=="empty"{x[$2]=1; next} NR!=FNR && $1=="control" && !($2 in x) && !s[$2]++ {print $2 "\tcontrol"}' all_rows.tsv all_rows.tsv > ctl_all.tsv
  nc=$(wc -l < ctl_all.tsv); k=$(( nc / 40 )); [ $k -lt 1 ] && k=1
  gawk -v k=$k '(NR - 1) % k == 0 && m++ < 40' ctl_all.tsv >> ids.tsv
fi
gawk -F'\t' -v OFS='\t' 'NR==FNR{k[$1]=$2; next} ($2 in k){$1=k[$2]; print}' ids.tsv all_rows.tsv > rows.tsv
echo "copies: $(gawk -F'\t' '{n[$2]++} END{for(k in n) printf "%s %d  ", k, n[k]}' ids.tsv); rows (copy x target): $(wc -l < rows.tsv)"

# 2. windows (source assembly) and the sequence between them, source and target
: > windows.fa; : > between.tsv
while IFS=$'\t' read -r kind id src fam len tgt st gap dL dR c s e tc ts pL pR; do
  if ! [ -e "w_$id.done" ]; then
    { echo ">${id}_L"; samtools faidx "${GF[$src]}" "$c:$((s-dL-400))-$((s-1-dL))" | gawk 'NR>1' | tr -d '\n'; echo
      echo ">${id}_R"; samtools faidx "${GF[$src]}" "$c:$((e+1+dR))-$((e+dR+400))" | gawk 'NR>1' | tr -d '\n'; echo; } >> windows.fa
    { echo ">src"; samtools faidx "${GF[$src]}" "$c:$((s-dL))-$((e+dR))" | gawk 'NR>1'; } > "b_${id}_src.fa"; touch "w_$id.done"
  fi
  if [ "$ts" = + ]; then b1=$((pL-dL+1)); b2=$((pR+dR-1)); else b1=$((pR-dR+1)); b2=$((pL+dL-1)); fi
  if [ $b2 -ge $b1 ]; then { echo ">tgt"; samtools faidx "${GF[$tgt]}" "$tc:$b1-$b2" | gawk 'NR>1'; } > "b_${id}_$tgt.fa"; else echo ">tgt" > "b_${id}_$tgt.fa"; fi
  printf '%s\t%s\t%s\t%s\t%s\n' "$id" "$tgt" "$((len + dL + dR))" "$((gap + dL + dR))" "$(gawk '!/^>/{n+=length} END{print n+0}' "b_${id}_$tgt.fa")" >> between.tsv
done < rows.tsv
# check: the extracted target span has the length D_tgt
gawk -F'\t' '($4 > 0 ? $4 : 0) != $5 { print "FATAL: target span " $1 " " $2 ": D_tgt " $4 " but extracted " $5; bad = 1 } END { exit bad }' between.tsv
nw=$(gawk '/^>/' windows.fa | wc -l); [ "$nw" -eq $((2 * $(wc -l < ids.tsv))) ] || { echo "FATAL: $nw windows for $(wc -l < ids.tsv) copies"; exit 1; }; echo "windows: $nw"

# 3a. family bp between the windows (ssearch36 as outside_trace.sh line 88-90)
fambp() { ssearch36 -n -z 3 -E 1000 -m 8C -T 4 "$Q/${1}x2.fa" "$2" 2>/dev/null | \
          gawk '!/^#/ && $12>=60 {s=($9<$10)?$9:$10; e=($9<$10)?$10:$9; print s"\t"e}' | sort -k1,1n | \
          gawk '{ if(n && $1<=ce){ if($2>ce) ce=$2 } else { if(n) tot+=ce-cs+1; cs=$1; ce=$2; n=1 } } END{ if(n) tot+=ce-cs+1; print tot+0 }'; }
: > fam.tsv
while IFS=$'\t' read -r kind id src fam len tgt rest; do
  printf '%s\t%s\t%s\t%s\n' "$id" "$tgt" "$(fambp "$fam" "b_${id}_src.fa")" "$(fambp "$fam" "b_${id}_$tgt.fa")" >> fam.tsv
done < rows.tsv
echo "family bp done"

# 3b. reads: windows as reference, one minimap2 per read set (formosa once, for Flat and Fmex)
run_reads() {   # $1 label, $2 fastq.gz
  if [ "$MODE" = toy ]; then pigz -dc "$2" | gawk 'NR <= 400000'; else pigz -dc -p 4 "$2"; fi | \
    minimap2 -c -x map-hifi -t 8 --secondary=no windows.fa - 2> "mm_$1.log" | \
    gawk -F'\t' -v OFS='\t' '($9-$8) >= 350 && $10/$11 >= 0.90 { print $1, $2, $3, $4, $5, $6, $8, $9 }' > "hits_$1.tsv"
  echo "  reads $1: $(gawk '{n[$1]=1} END{print length(n)}' "hits_$1.tsv") reads with a window hit"
}
for f in lat mex formosa; do
  case $f in lat) fq=${RD[lat]};; mex) fq=${RD[mex]};; formosa) fq=${RD[Flat]};; esac
  [ "$MODE" = toy ] && [ "$f" != formosa ] && continue
  run_reads $f "$fq" &
done
wait
for f in $( [ "$MODE" = toy ] && echo formosa || echo lat mex formosa ); do [ -f "hits_$f.tsv" ] || { echo "FATAL: no hits file for $f"; tail -5 "mm_$f.log"; exit 1; }; done
: > read_dist.tsv
# distance between the windows in each read carrying both: L inner end = window pos 400, R inner end = window pos 0
for f in lat mex formosa; do
  [ -s "hits_$f.tsv" ] || continue
  gawk -F'\t' -v OFS='\t' -v f=$f '
    { w=$6; side=substr(w, length(w)); id=substr(w, 1, length(w)-2); k=$1 SUBSEP id
      if (side=="L") { if ($5=="+") iL[k]=$4+(400-$8); else iL[k]=$3-(400-$8); sL[k]=$5 }
      else           { if ($5=="+") iR[k]=$3-$7;       else iR[k]=$4+$7;       sR[k]=$5 } }
    END { for (k in iL) if ((k in iR) && sL[k]==sR[k]) { split(k, a, SUBSEP); d = (sL[k]=="+") ? iR[k]-iL[k] : iL[k]-iR[k]; print a[2], f, a[1], d } }' \
    "hits_$f.tsv" >> read_dist.tsv
done
echo "read distances: $(wc -l < read_dist.tsv)"

# 4. one line per copy: window distance D and family bp in each assembly (NA = trace did not place both flanks there),
#    then the read distances of each fish (sorted; formosa = Flat + Fmex)
gawk -F'\t' -v OFS='\t' '
  FILENAME=="between.tsv"   { D[$1,$2]=$4; D[$1,"src"]=$3; next }
  FILENAME=="fam.tsv"       { F[$1,$2]=$4; F[$1,"src"]=$3; next }
  FILENAME=="read_dist.tsv" { r[$1,$2] = r[$1,$2] (r[$1,$2]==""?"":",") $4; next }
  FILENAME=="ids.tsv"       { kind[$1]=$2; order[++n]=$1; next }
  { src[$2]=$3; fam[$2]=$4 }
  END { for (i = 1; i <= n; i++) { id = order[i]; line = kind[id] OFS id OFS src[id] OFS fam[id]
          split("lat mex Flat Fmex", A, " ")
          for (j = 1; j <= 4; j++) { a = A[j]; k = (a == src[id]) ? "src" : a
            line = line OFS ((id SUBSEP k) in D ? D[id,k] : "NA") (a == src[id] ? "*" : "") OFS ((id SUBSEP k) in F ? F[id,k] : "NA") }
          split("lat mex formosa", B, " ")
          for (j = 1; j <= 3; j++) { m = split(r[id,B[j]], v, ","); asort(v); s = ""; for (q = 1; q <= m; q++) s = s (q > 1 ? "," : "") v[q]; line = line OFS s }
          print line } }' between.tsv fam.tsv read_dist.tsv ids.tsv rows.tsv > summary.tsv
printf 'kind\tid\tsrc\tfam\tD_lat\tfam_lat\tD_mex\tfam_mex\tD_Flat\tfam_Flat\tD_Fmex\tfam_Fmex\treads_lat\treads_mex\treads_formosa\n' | cat - summary.tsv > summary_h.tsv
echo "(D = bases between the two windows; * = source assembly; fam = family bp between them)"
gawk 'NR <= 60' summary_h.tsv | cut -c1-300
echo READCHECK_DONE
