#!/usr/bin/env bash
# =============================================================================
# Stage 22 outside, step e2: trace each copy to the same place in every other assembly, by single-copy flanks.
# Port of the one-off solo_orth_2026-11-18/trace2.sh (KIT, CLsat revision): same rules and commands; genomes, queries
# and the BLAST database folder from arguments instead of fixed paths, assemblies from genomes.tsv.
# Rules: flank = the nearest WIN-bp window (0-4.6 kb from the copy, 200-bp steps) that is single-copy in its own assembly
# (one megablast hit >= WIN/2 bp at >= 90%); its distance is added back when the inner end is projected in the target;
# in a target, the flank's inner end must be in the best hit (second best < 0.9 x best bits); a place = both flanks on
# one contig, same orientation, in order, inner ends <= 50 kb apart. Between the inner ends: CLsat by ssearch36 against
# the doubled family consensus (>= 60 bits): present; no CLsat and <= 50 bp: empty when both windows touch the copy
# (dL = dR = 0), place_uncertain when a window is farther out (an indel in between shifts the place); else other_sequence.
# Usage: outside_trace.sh <copies.tsv> <genomes.tsv> <queries_dir> <db_dir> <out_dir>
#   copies.tsv   id code contig start1 end family subfamily      genomes.tsv  code fasta (indexed)
#   db_dir       BLAST databases <code>.* (made here when absent; kept for reruns)
# Output: <out_dir>/status.tsv (id code subfamily len target hitL hitR status gap clsat_bp), regions.tsv,
#         flanks_used.tsv, aln/<id>.aln.fa (source copy +- SHOW bp and every place found; mafft --localpair)
# Environment: THREADS [24], WIN [400], SHOW [300], JOBS [1], MAFFT_THREADS [1] (mafft with more than one thread gave different
#   alignments for the same input from run to run, 2026-12-04 test t18b; one thread is reproducible)
# Tools: blastn, makeblastdb, ssearch36, samtools, mafft, gawk.
# =============================================================================
set -euo pipefail
[[ $# -eq 5 ]] || { echo "Usage: $0 <copies.tsv> <genomes.tsv> <queries_dir> <db_dir> <out_dir>" >&2; exit 1; }
IN=$1; GENOMES=$2; Q=$3; DB=$4; OUT=$5; T=${THREADS:-24}
WIN=${WIN:-400}; SHOW=${SHOW:-300}
for t in blastn makeblastdb ssearch36 samtools mafft gawk; do command -v "$t" > /dev/null || { echo "$t not in PATH" >&2; exit 1; }; done
declare -A GF=()
ASMS=""
while IFS=$'\t' read -r code g; do [[ -n "$code" && "${code:0:1}" != "#" ]] || continue; GF[$code]=$g; ASMS+="$code "; done < "$GENOMES"
mkdir -p "$DB" "$OUT"/{fl,hit,reg,aln}
for a in $ASMS; do [ -s "$DB/$a.nsq" ] || [ -s "$DB/$a.00.nsq" ] || makeblastdb -in "${GF[$a]}" -dbtype nucl -out "$DB/$a" > /dev/null; done

rc() { rev | tr ACGTacgtNn TGCAtgcaNn; }
seqof() { samtools faidx "${GF[$1]}" "$2:$3-$4" | grep -v '>' | tr -d '\n'; }

# one copy: the per-copy rows go to <out_dir>/part/<id>.{flanks,status,regions}; joined in input order at the end
trace_one() {
  IFS=$'\t' read -r id a c s e fam sub <<< "$1"
  P=$OUT/part/$id; : > "$P.flanks"; : > "$P.status"; : > "$P.regions"
  L=$(awk -v c="$c" '$1==c{print $2}' "${GF[$a]}.fai")
  # candidate flank windows: WIN bp at distance d = 0, 200, ... , 4600 from the copy on each side
  : > "$OUT/fl/$id.cand.fa"
  for d in $(seq 0 200 4600); do
    l2=$((s-1-d)); l1=$((l2-WIN+1)); r1=$((e+1+d)); r2=$((r1+WIN-1))
    [ $l1 -ge 1 ] && { echo ">L_$d"; seqof $a "$c" $l1 $l2; echo; } >> "$OUT/fl/$id.cand.fa"
    [ $r2 -le $L ] && { echo ">R_$d"; seqof $a "$c" $r1 $r2; echo; } >> "$OUT/fl/$id.cand.fa"
  done
  # single-copy test in its own assembly: exactly one hit >= half the window at >= 90%; keep the nearest such window
  blastn -task megablast -query "$OUT/fl/$id.cand.fa" -db "$DB/$a" -perc_identity 90 -evalue 1e-20 -num_threads $T \
         -outfmt '6 qseqid length' -max_target_seqs 50 | awk -v h=$((WIN/2)) '$2>=h{n[$1]++} END{for(k in n) print k"\t"n[k]}' \
         > "$OUT/fl/$id.cn.tsv"
  dL=$(awk -F'\t' '$1~/^L_/ && $2==1{split($1,x,"_"); print x[2]}' "$OUT/fl/$id.cn.tsv" | sort -n | head -1)
  dR=$(awk -F'\t' '$1~/^R_/ && $2==1{split($1,x,"_"); print x[2]}' "$OUT/fl/$id.cn.tsv" | sort -n | head -1)
  okL=0; okR=0; : > "$OUT/fl/$id.fa"
  [ -n "$dL" ] && { okL=1; echo ">${id}_L"; seqof $a "$c" $((s-dL-WIN)) $((s-1-dL)); echo; } >> "$OUT/fl/$id.fa"
  [ -n "$dR" ] && { okR=1; echo ">${id}_R"; seqof $a "$c" $((e+1+dR)) $((e+dR+WIN)); echo; } >> "$OUT/fl/$id.fa"
  dL=${dL:-0}; dR=${dR:-0}; qL=$WIN
  printf '%s\tL_window_distance=%s\tR_window_distance=%s\tL_unique=%s\tR_unique=%s\n' "$id" "$dL" "$dR" "$okL" "$okR" >> "$P.flanks"
  for t in $ASMS; do
    [ "$t" = "$a" ] && continue
    # per flank: best hit by bits; accept if it contains the inner end (within 50 bp) and second best < 0.9 x best
    [ -s "$OUT/fl/$id.fa" ] || { : > "$OUT/hit/$id.$t.tsv"; }
    [ -s "$OUT/fl/$id.fa" ] && blastn -task megablast -query "$OUT/fl/$id.fa" -db "$DB/$t" -evalue 1e-20 -num_threads $T -max_target_seqs 20 \
      -outfmt '6 qseqid sseqid pident length qstart qend sstart send bitscore' > "$OUT/hit/$id.$t.tsv"
    res=$(awk -v oL=$okL -v oR=$okR -v qL=$qL -v dL=$dL -v dR=$dR -v id=$id '
      { k=$1; if(!(k in b1) || $9>b1[k]){ b2[k]=b1[k]; b1[k]=$9; h[k]=$0 } else if($9>b2[k]) b2[k]=$9 }
      END{
        for(side=0; side<2; side++){
          k = side==0 ? id"_L" : id"_R"; ok = side==0 ? oL : oR
          if(!ok){ out[side]="nonunique"; continue }
          if(!(k in h)){ out[side]="nohit"; continue }
          if(b2[k]!="" && b2[k]>=0.9*b1[k]){ out[side]="ambiguous"; continue }
          split(h[k],x,"\t"); qs=x[5]; qe=x[6]; ss=x[7]; se=x[8]; str=(se>=ss)?"+":"-"
          # inner end projected to the copy boundary over the window distance (dL, dR)
          if(side==0){ if(qe<qL-50){ out[side]="innerend_missing"; continue }; tin = (str=="+") ? se+(qL-qe)+dL : se-(qL-qe)-dL }
          else       { if(qs>51){ out[side]="innerend_missing"; continue };    tin = (str=="+") ? ss-(qs-1)-dR : ss+(qs-1)+dR }
          out[side]=x[2]":"tin":"str":"x[3]
        }
        print out[0]"\t"out[1]
      }' "$OUT/hit/$id.$t.tsv")
    hL=$(echo "$res" | cut -f1); hR=$(echo "$res" | cut -f2)
    status=""; gap=NA; clsat=0; reg=""
    if [[ "$hL" == *:*:* && "$hR" == *:*:* ]]; then
      IFS=: read -r cL pL sL iL <<< "$hL"; IFS=: read -r cR pR sR iR <<< "$hR"
      if [ "$cL" = "$cR" ] && [ "$sL" = "$sR" ]; then
        if [ "$sL" = "+" ]; then gap=$((pR-pL-1)); a1=$((pL+1)); a2=$((pR-1)); else gap=$((pL-pR-1)); a1=$((pR+1)); a2=$((pL-1)); fi
        if [ $gap -ge -50 ] && [ $gap -le 50000 ]; then
          if [ $gap -gt 0 ]; then
            { echo ">gap"; seqof $t "$cL" $a1 $a2; echo; } > "$OUT/reg/$id.$t.gap.fa"
            clsat=$(ssearch36 -n -z 3 -E 1000 -m 8C -T 4 "$Q/${fam}x2.fa" "$OUT/reg/$id.$t.gap.fa" 2>/dev/null | \
                    awk '!/^#/ && $12>=60 {s=($9<$10)?$9:$10; e=($9<$10)?$10:$9; print s"\t"e}' | sort -k1,1n | \
                    awk '{ if(n && $1<=ce){ if($2>ce) ce=$2 } else { if(n) tot+=ce-cs+1; cs=$1; ce=$2; n=1 } } END{ if(n) tot+=ce-cs+1; print tot+0 }')
          fi
          # empty only when both windows touch the copy: with a window dL/dR bp away, an indel between window and copy
          # shifts the projected place (molly SFmex01455 -> mex, Smex01059 -> Fmex: the copy is there, the indel 1.4-1.9 kb
          # away; whole-genome alignment called 43 of 66 such rows present), so the row is place_uncertain (owner 2026-12-04)
          if [ "$clsat" -gt 0 ]; then status=present
          elif [ $gap -le 50 ]; then if [ "$dL" -eq 0 ] && [ "$dR" -eq 0 ]; then status=empty; else status=place_uncertain; fi
          else status=other_sequence; fi
          # region for the alignment: SHOW bp of each flank + the gap, in the source orientation
          if [ "$sL" = "+" ]; then r1=$((pL-SHOW+1)); r2=$((pR+SHOW-1)); else r1=$((pR-SHOW+1)); r2=$((pL+SHOW-1)); fi
          [ $r1 -lt 1 ] && r1=1                               # a place within SHOW bp of the target contig start
          if [ $r2 -ge $r1 ]; then reg="$cL:$r1-$r2:$sL"; fi  # none when projected wholly before the contig start
        else status=flanks_too_far; fi
      else status=flanks_disagree; fi
    elif [[ "$hL" == *:*:* || "$hR" == *:*:* ]]; then status=one_flank_only
      # region for the alignment: SHOW bp of the found flank + copy length + SHOW bp beyond, in the source orientation
      n=$((e-s+1))
      if [[ "$hL" == *:*:* ]]; then IFS=: read -r cX pX sX iX <<< "$hL"
        if [ "$sX" = "+" ]; then r1=$((pX-SHOW+1)); r2=$((pX+n+SHOW)); else r1=$((pX-n-SHOW)); r2=$((pX+SHOW-1)); fi
      else IFS=: read -r cX pX sX iX <<< "$hR"
        if [ "$sX" = "+" ]; then r1=$((pX-n-SHOW)); r2=$((pX+SHOW-1)); else r1=$((pX-SHOW+1)); r2=$((pX+n+SHOW)); fi
      fi
      [ $r1 -lt 1 ] && r1=1
      # the projected place may lie wholly before the contig start (molly h1tg000045l: end -488): no alignment row
      if [ $r2 -ge $r1 ]; then reg="$cX:$r1-$r2:$sX:one_flank"; fi
    else status=not_found; fi
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$id" "$a" "$sub" "$((e-s+1))" "$t" "$hL" "$hR" "$status" "$gap" "$clsat" >> "$P.status"
    [ -n "$reg" ] && printf '%s\t%s\t%s\n' "$id" "$t" "$reg" >> "$P.regions"
  done
  # alignment: source copy with SHOW bp flanks, then every target place found by both flanks
  s1=$((s-SHOW)); [ $s1 -lt 1 ] && s1=1; e1=$((e+SHOW)); [ $e1 -gt $L ] && e1=$L
  { echo ">${id}|${a}|${c}:$s1-$e1|${sub}|source"; seqof $a "$c" $s1 $e1; echo
    awk -v id=$id '$1==id' "$P.regions" 2>/dev/null | while IFS=$'\t' read -r _ t r; do
      IFS=: read -r rc_ rr st kind <<< "$r"; r1=${rr%-*}; r2=${rr#*-}
      stt=$(awk -F'\t' -v id=$id -v t=$t '$1==id && $5==t{print $8 (($10>0)?"_CLsat"$10"bp":"")}' "$P.status")
      echo ">${id}|${t}|${rc_}:${r1}-${r2}|${st}|${stt}"
      if [ "$st" = "+" ]; then seqof $t "$rc_" $r1 $r2; else seqof $t "$rc_" $r1 $r2 | rc; fi; echo
    done; } > "$OUT/aln/$id.in.fa"
  n=$(grep -c '>' "$OUT/aln/$id.in.fa")
  # a sequence over 10 kb (a place up to 50 kb wide) goes to mafft --auto, as outside_views.py's mafft(): --localpair
  # needs memory of the order of the squared length (a 47.6-kb molly place took > 96 GB, job 34590807)
  maxl=$(awk '/^>/ { if (n > m) m = n; n = 0; next } { n += length($0) } END { if (n > m) m = n; print m + 0 }' "$OUT/aln/$id.in.fa")
  if [ "$n" -ge 2 ]; then
    if [ "$maxl" -gt 10000 ]; then mafft --quiet --thread "${MAFFT_THREADS:-1}" --auto "$OUT/aln/$id.in.fa" > "$OUT/aln/$id.aln.fa"
    else mafft --quiet --thread "${MAFFT_THREADS:-1}" --localpair --maxiterate 1000 "$OUT/aln/$id.in.fa" > "$OUT/aln/$id.aln.fa"; fi
  fi
  echo "$id done ($n sequences)" >&2
}

# copies run JOBS at a time (each copy is independent; rows joined in input order, so the output does not depend on JOBS)
J=${JOBS:-1}
rm -rf -- "$OUT/part"; mkdir -p "$OUT/part"
declare -p GF > "$OUT/part/gf.sh"
export OUT DB Q WIN SHOW T ASMS
export -f rc seqof trace_one
gawk 'NF' "$IN" | xargs -d '\n' -n 1 -P "$J" bash -c 'set -euo pipefail; source "$OUT/part/gf.sh"; trace_one "$1"' _
gawk -F'\t' -v P="$OUT/part" -v O="$OUT" 'BEGIN { split("flanks status regions", k, " "); split("flanks_used.tsv status.tsv regions.tsv", o, " ")
        for (i = 1; i <= 3; i++) printf "" > (O "/" o[i]) }
    NF { for (i = 1; i <= 3; i++) { f = P "/" $1 "." k[i]
             while ((r = (getline l < f)) > 0) print l > (O "/" o[i])
             if (r < 0) { print "outside_trace: missing " f > "/dev/stderr"; exit 1 }
             close(f) } }' "$IN"
rm -rf -- "$OUT/part"
