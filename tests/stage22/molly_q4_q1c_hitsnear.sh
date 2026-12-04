#!/bin/bash
#SBATCH -J q4near
#SBATCH -c 2
#SBATCH --mem=12G
#SBATCH -t 01:00:00
#SBATCH -o /scratch/sk4386/molly_final/s22/q4/q1c.%j.log
set -euo pipefail
trap 'echo ERR line $LINENO >&2' ERR
export PATH=/scratch/sk4386/envs/satwf/bin:/home/sk4386/.conda/envs/bioinfo/bin:/scratch/sk4386/envs/molly/bin:$PATH LC_ALL=C TMPDIR=/scratch/sk4386/molly_final/s22/tmp
O=/scratch/sk4386/molly_final/run_loci_s22/outside
cd /scratch/sk4386/molly_final/s22/q4/q1
# flanks of interest: isolated (C4a/C4b) noTRF copies, all tandemTRF isolated copies, and random windows
gawk -F'\t' '$2=="noTRF"&&($16 ~ /^C4/){print $1"|L";print $1"|R"}' q1_copies_categories2.tsv > fl_noTRF.lst
gawk -F'\t' '$2=="tandemTRF"&&($16 ~ /^C4/){print $1"|L";print $1"|R"}' q1_copies_categories2.tsv > fl_tandem.lst
gawk 'NR>1{print $1"|L"}' /dev/null > /dev/null
for a in lat mex Flat Fmex; do
 gawk -F'\t' -v a=$a 'NR==1{for(i=1;i<=NF;i++)h[$i]=i;next} $h["copy"]==a{print $h["contig"],$h["start0"],$h["end"]}' OFS='\t' $O/copies.tsv | sort -k1,1 -k2,2n > cop_$a.bed
 cat hits_$a.tsv | gawk -F'\t' -v OFS='\t' '
  BEGIN{while((getline l < "flanks_every.tsv")>0){split(l,x,"\t"); loc=x[2]; i=match(loc,/:[0-9]+-[0-9]+$/); c[x[1]]=substr(loc,1,i-1); split(substr(loc,i+1),b,"-"); s[x[1]]=b[1]; e[x[1]]=b[2]}
        while((getline l < "fl_noTRF.lst")>0)G[l]="noTRF"; while((getline l < "fl_tandem.lst")>0)G[l]="tandem"}
  { q=$1; g=(q in G)?G[q]:(q ~ /^RND_/?"random":""); if(g=="")next; if($4<100||$3<75)next; lo=$7<$8?$7:$8; hi=$7<$8?$8:$7; if($2==c[q]&&hi>=s[q]-400&&lo<=e[q]+400)next; print $2,lo-1,hi,q,g}' | sort -k1,1 -k2,2n > hitbed_$a.bed
 bedtools closest -a hitbed_$a.bed -b cop_$a.bed -d -t first > closest_$a.tsv
done
cat closest_*.tsv | gawk -F'\t' '{q=$4;g=$5;n[q]++;if($9>=0&&$NF<=1000)nn[q]++;G[q]=g} END{for(q in n)print q,G[q],n[q],nn[q]+0}' OFS='\t' > flank_hits_near.tsv
echo "per flank: group, hits, hits within 1 kb of an outside copy -> fraction of flanks where >=50% of hits are copy-adjacent, and flanks with >=10 hits"
gawk -F'\t' '$3>=10{t[$2]++; if($4/$3>=0.5)m[$2]++} END{for(g in t)printf "%s flanks_with_>=10_hits=%d  of_which_majority_of_hits_within_1kb_of_an_outside_copy=%d (%.1f%%)\n",g,t[g],m[g]+0,100*m[g]/t[g]}' flank_hits_near.tsv
echo DONE
