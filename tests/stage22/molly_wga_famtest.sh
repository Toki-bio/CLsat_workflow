#!/bin/bash
# molly_wga_famtest.sh - CLsat family test of one target region, same commands as outside_trace.sh:
# ssearch36 -n -z 3 -E 1000 -m 8C -T 4 <family>x2.fa <region.fa>, hits >= 60 bits, merged covered bp.
# Usage: molly_wga_famtest.sh <key> <fasta> <contig> <a1> <a2> <family>   prints: key <tab> clsat_bp
set -euo pipefail
Q=/scratch/sk4386/molly_final/run_loci_s22/outside/q
key=$1; fa=$2; c=$3; a1=$4; a2=$5; fam=$6
r=$TMPDIR/ft.$key.fa
samtools faidx "$fa" "$c:$a1-$a2" > "$r"
bp=$(ssearch36 -n -z 3 -E 1000 -m 8C -T 4 "$Q/${fam}x2.fa" "$r" 2>/dev/null | \
     gawk '!/^#/ && $12>=60 {s=($9<$10)?$9:$10; e=($9<$10)?$10:$9; print s"\t"e}' | sort -k1,1n | \
     gawk '{ if(n && $1<=ce){ if($2>ce) ce=$2 } else { if(n) tot+=ce-cs+1; cs=$1; ce=$2; n=1 } } END{ if(n) tot+=ce-cs+1; print tot+0 }')
rm -f "$r"
printf '%s\t%s\n' "$key" "$bp"
