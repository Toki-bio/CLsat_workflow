#!/usr/bin/env bash
# =============================================================================
# Stage 22 outside, step f1: read check of the traced copies with each animal's own long reads (no assembly is used in
# the test itself). For each copy: the two single-copy flank windows chosen by outside_trace.sh (<trace_dir>/fl/<id>.fa,
# distances in <trace_dir>/flanks_used.tsv). Reads holding window words are fished; in each read both windows are
# located (megablast, best piece >= 150 bp at >= 85 %, reaching the window end next to the copy); the allele = the
# sequence between the projected copy ends; CLsat in it by ssearch36 (>= 60 bits). In a hybrid, each spanning read is
# assigned to the assembly whose place region it matches best (<trace_dir>/aln/<id>.in.fa).
# Port of the one-off solo_orth_2026-11-18/readcheck3.sh (KIT, CLsat revision, 2026-11-30): same rules and commands;
# inputs from arguments; animals = assembly codes with the same read list (named after the first such code).
# Repeat words: words seen >= WF_MIN times in the first WF_READS reads of the first animal are dropped before fishing
# (the one-off word_filter.sh: 50,000 D. valentini reads, >= 5; a repeat word otherwise fishes GBs of reads); DROP=<file>
# gives the list instead.
# Usage: outside_readcheck.sh <ids.txt> <copies.tsv> <trace_dir> <queries_dir> <genomes.tsv> <reads.tsv> <out_dir>
#   ids.txt      copy ids (both flank windows single-copy)     copies.tsv  id code contig start1 end family subfamily
#   reads.tsv    code <TAB> read file (.bam, or FASTA)         genomes.tsv code fasta (order of the animals)
# Output: <out_dir>/reads.tsv  animal id read strand winL_id winR_id allele_bp CLsat_bp best_assembly best_bits second_bits
# Environment: DROP (file of words to drop), WF_READS [50000; 0 = no filter], WF_MIN [5]
# Tools: samtools, blastn, makeblastdb, ssearch36, gawk, grep (-F on the read stream: the one large-file exception).
# =============================================================================
set -euo pipefail
[[ $# -eq 7 ]] || { echo "Usage: $0 <ids.txt> <copies.tsv> <trace_dir> <queries_dir> <genomes.tsv> <reads.tsv> <out_dir>" >&2; exit 1; }
IDS=$1; TAB=$2; TR=$3; Q=$4; GENOMES=$5; READS=$6; OUT=$7
WF_READS=${WF_READS:-50000}; WF_MIN=${WF_MIN:-5}
for t in samtools blastn makeblastdb ssearch36 gawk; do command -v "$t" > /dev/null || { echo "$t not in PATH" >&2; exit 1; }; done
mkdir -p "$OUT"
declare -A RL=() SEEN=()
SPECS=()
while IFS=$'\t' read -r code f; do [[ -n "$code" && "${code:0:1}" != "#" ]] && RL[$code]+="${RL[$code]:+,}$f"; done < "$READS"
while IFS=$'\t' read -r code _; do
    [[ -n "${RL[$code]:-}" ]] || continue
    [[ -n "${SEEN[${RL[$code]}]:-}" ]] && continue
    SEEN[${RL[$code]}]=1; SPECS+=("$code:${RL[$code]}")
done < "$GENOMES"
[[ ${#SPECS[@]} -gt 0 ]] || { echo "no reads for any code" >&2; exit 1; }
# 1. words: 25-mers every 8 bp from both windows of every place, both strands, no low-complexity
: > "$OUT/windows.fa"
while read -r id; do cat "$TR/fl/$id.fa" >> "$OUT/windows.fa"; done < "$IDS"
awk '/^>/{next}{s=toupper($0); for(i=1;i+24<=length(s);i+=8){w=substr(s,i,25); if(w~/N/) continue;
      n["A"]=gsub(/A/,"A",w); n["C"]=gsub(/C/,"C",w); n["G"]=gsub(/G/,"G",w); n["T"]=gsub(/T/,"T",w);
      if(n["A"]>14||n["C"]>14||n["G"]>14||n["T"]>14) continue; if(w~/AAAAAA|CCCCCC|GGGGGG|TTTTTT/) continue; print w}}' \
  "$OUT/windows.fa" | sort -u > "$OUT/words1.txt"
rev "$OUT/words1.txt" | tr ACGT TGCA | cat "$OUT/words1.txt" - | sort -u > "$OUT/words.txt"
echo "words: $(wc -l < "$OUT/words.txt")" >&2
if [ -z "${DROP:-}" ] && [ "$WF_READS" -gt 0 ]; then
  # repeat words (word_filter.sh): count every word in the first WF_READS reads of the first animal's first read file
  f1=${SPECS[0]#*:}; f1=${f1%%,*}
  set +o pipefail
  case $f1 in
    *.bam) samtools view -F 0x900 "$f1" | gawk -F'\t' -v n="$WF_READS" 'NR > n { exit } { print $10 }' ;;
    *) gawk -v n="$WF_READS" '/^>/ { if (s != "") { print s; if (++k >= n) exit } s = ""; next } { s = s $0 } END { if (s != "" && k < n) print s }' "$f1" ;;
  esac > "$OUT/wf_sample.txt"
  set -o pipefail
  { grep -o -F -f "$OUT/words.txt" "$OUT/wf_sample.txt" || true; } | sort | uniq -c \
    | gawk -v m="$WF_MIN" '$1 >= m { print $2 }' > "$OUT/drop_words.txt"
  rm -f "$OUT/wf_sample.txt"; DROP=$OUT/drop_words.txt
  echo "repeat words (seen >= $WF_MIN times in $WF_READS reads): $(wc -l < "$DROP")" >&2
fi
if [ -n "${DROP:-}" ] && [ -s "$DROP" ]; then grep -v -x -F -f "$DROP" "$OUT/words.txt" > "$OUT/words.f" && mv "$OUT/words.f" "$OUT/words.txt"; echo "words after dropping repeats: $(wc -l < "$OUT/words.txt")" >&2; fi
# 2. fish per animal (in parallel): reads holding >= 1 word; spanning is decided by blast below
PIDS=()
for spec in "${SPECS[@]}"; do
  animal=${spec%%:*}; files=${spec#*:}
  (
    set +e
    # primary records only (-F 0x900): an aligned BAM repeats a read in its secondary/supplementary records
    for f in ${files//,/ }; do
      case "$f" in
        *.bam) samtools view -F 0x900 -@ 4 "$f" | awk -F'\t' '{print ">"$1"\n"$10}' || exit 1 ;;
        *)     awk '/^>/{if(s)print h"\n"s; h=$1; s=""; next}{s=s $0} END{if(s)print h"\n"s}' "$f" || exit 1 ;;
      esac
    done | grep -B1 --no-group-separator -F -f "$OUT/words.txt" > "$OUT/reads_$animal.fa"
    st=("${PIPESTATUS[@]}")
    # grep exit 1 = no read holds a word (allowed); a failed read file or a grep error stops the step
    if [ "${st[0]}" -ne 0 ] || [ "${st[1]}" -gt 1 ]; then echo "$animal: reading or fishing the reads failed" >&2; exit 1; fi
    echo "$animal fished $(grep -c '>' "$OUT/reads_$animal.fa")" >&2
  ) &
  PIDS+=("$!:$animal")
done
for p in "${PIDS[@]}"; do wait "${p%%:*}" || { echo "read fishing failed for ${p#*:}" >&2; exit 1; }; done
# 3. per animal and place: spanning reads, allele length, CLsat, assignment
printf 'animal\tid\tread\tstrand\twinL_id\twinR_id\tallele_bp\tCLsat_bp\tbest_assembly\tbest_bits\tsecond_bits\n' > "$OUT/reads.tsv"
for spec in "${SPECS[@]}"; do
  animal=${spec%%:*}; R="$OUT/reads_$animal.fa"; [ -s "$R" ] || continue
  makeblastdb -in "$R" -dbtype nucl -out "$OUT/db_$animal" > /dev/null; samtools faidx "$R"
  while read -r id; do
    fam=$(awk -F'\t' -v id=$id '$1==id{print $6}' "$TAB")
    dL=$(awk -F'\t' -v id=$id '$1==id{split($2,x,"="); print x[2]}' $TR/flanks_used.tsv)
    dR=$(awk -F'\t' -v id=$id '$1==id{split($3,x,"="); print x[2]}' $TR/flanks_used.tsv)
    blastn -task megablast -query "$TR/fl/$id.fa" -db "$OUT/db_$animal" -evalue 1e-20 -perc_identity 85 -max_target_seqs 5000 \
      -outfmt '6 qseqid sseqid pident length qstart qend sstart send bitscore slen' 2>/dev/null | \
    awk -v id=$id -v dL=$dL -v dR=$dR '$4>=150 {
        k=$2 SUBSEP $1; if(!(k in b) || $9>b[k]){ b[k]=$9; h[k]=$0 } }
      END{ for(k in h){ split(k,kk,SUBSEP); r=kk[1]; side=(kk[2]~/_L$/)?"L":"R"; H[r,side]=h[k]; R_[r]=1 }
        for(r in R_){ if(!((r,"L") in H) || !((r,"R") in H)) continue
          split(H[r,"L"],a,"\t"); split(H[r,"R"],c,"\t")
          sa=(a[8]>=a[7])?"+":"-"; sc=(c[8]>=c[7])?"+":"-"; if(sa!=sc) continue
          if(a[6]<350 || c[5]>51) continue      # best piece must reach the window end next to the copy
          # inner ends projected over the window distance; L window end = q 400, R window start = q 1
          if(sa=="+"){ pL=a[8]+(400-a[6])+dL; pR=c[7]-(c[5]-1)-dR; al=pR-pL-1; a1=pL+1; a2=pR-1 }
          else       { pL=a[8]-(400-a[6])-dL; pR=c[7]+(c[5]-1)+dR; al=pL-pR-1; a1=pR+1; a2=pL-1 }
          if(al<-100 || al>60000) continue
          printf "%s\t%s\t%s\t%s\t%s\t%s\t%d\t%d\n", id, r, sa, a[3], c[3], al, a1, a2 } }' > "$OUT/span.$animal.$id.tsv"
    while IFS=$'\t' read -r _ r st iL iR al a1 a2; do
      cl=0
      if [ "$al" -gt 20 ]; then
        samtools faidx "$R" "$r:$a1-$a2" > "$OUT/tmp.$animal.fa"
        cl=$(ssearch36 -n -z 3 -E 1000 -m 8C -T 4 "$Q/${fam}x2.fa" "$OUT/tmp.$animal.fa" 2>/dev/null | \
             awk '!/^#/ && $12>=60 {s=($9<$10)?$9:$10; e=($9<$10)?$10:$9; print s"\t"e}' | sort -k1,1n | \
             awk '{ if(n && $1<=ce){ if($2>ce) ce=$2 } else { if(n) tot+=ce-cs+1; cs=$1; ce=$2; n=1 } } END{ if(n) tot+=ce-cs+1; print tot+0 }')
      fi
      # assignment: read segment (windows + allele) against every place region of this copy (aln/<id>.in.fa)
      lo=$(( a1-500 < 1 ? 1 : a1-500 )); hi=$(( a2+500 ))
      samtools faidx "$R" "$r:$lo-$hi" > "$OUT/seg.$animal.fa" 2>/dev/null
      asg=$(blastn -task megablast -query "$OUT/seg.$animal.fa" -subject "$TR/aln/$id.in.fa" -outfmt '6 sseqid bitscore' 2>/dev/null | \
            awk '{split($1,x,"|"); a=x[2]; s[a]+=$2} END{for(k in s) print s[k]"\t"k}' | sort -k1,1gr | head -2 | \
            awk 'NR==1{b=$2; bb=$1} NR==2{sb=$1} END{printf "%s\t%s\t%s", b, bb, sb+0}')
      printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$animal" "$id" "$r" "$st" "$iL" "$iR" "$al" "$cl" "$asg" >> "$OUT/reads.tsv"
    done < "$OUT/span.$animal.$id.tsv"
  done < "$IDS"
done
echo done >&2
