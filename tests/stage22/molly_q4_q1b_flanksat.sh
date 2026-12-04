#!/bin/bash
#SBATCH -J q4fsat
#SBATCH -c 2
#SBATCH --mem=4G
#SBATCH -t 01:00:00
#SBATCH -o /scratch/sk4386/molly_final/s22/q4/q1b.%j.log
set -euo pipefail
trap 'echo ERR line $LINENO >&2' ERR
export PATH=/scratch/sk4386/envs/satwf/bin:/home/sk4386/.conda/envs/bioinfo/bin:/scratch/sk4386/envs/molly/bin:$PATH LC_ALL=C TMPDIR=/scratch/sk4386/molly_final/s22/tmp
cd /scratch/sk4386/molly_final/s22/q4/q1
F=/scratch/sk4386/molly_final/s22/molly_family_consensuses.fa
gawk -F'\t' '{print ">"$1"\n"$4}' flanks_every.tsv > flanks_every.fa
makeblastdb -in $F -dbtype nucl -out fam_db >/dev/null
blastn -task blastn -query flanks_every.fa -db fam_db -evalue 1e-3 -num_threads 2 -outfmt '6 qseqid sseqid pident length' -out flank_vs_fam.tsv
# per flank: longest hit to any family consensus (pident>=70)
gawk -F'\t' '$3>=70{if($4>m[$1])m[$1]=$4} END{for(q in m)print q,m[q]}' flank_vs_fam.tsv > flank_satlen.tsv
wc -l flank_satlen.tsv
# per copy / pseudo-copy: flanks without satellite hit (satlen<50), max count among them
gawk -F' ' -v OFS='\t' 'FILENAME=="flank_satlen.tsv"{sat[$1]=$2;next} {q=$1; split(q,a,"|"); sl=(q in sat)?sat[q]:0; id=a[1]; if(id ~ /^RND_/){split(id,b,"_"); id="RND_"b[2]"_"int((b[3]+1)/2)} ; if(sl>=50){ns[id]++} else {if($2>mx[id]||!(id in mx))mx[id]=$2; nn[id]++}; all[id]=1}
 END{for(id in all)print id,(id in mx)?mx[id]:"NA",nn[id]+0,ns[id]+0}' flank_satlen.tsv flank_counts.tsv > copy_nonsat_flank.tsv
gawk -F'\t' -v OFS='\t' 'FILENAME ~ /copy_nonsat/{m[$1]=$2;ns[$1]=$4;next} FILENAME ~ /sel.tsv/{g[$1]=$3;next} FNR==1{print $0,"nonsat_flank_max","n_satellite_flanks";next} {id=$1; print $0,(id in m)?m[id]:"NA",(id in ns)?ns[id]:0}' copy_nonsat_flank.tsv sel.tsv q1_copies_categories.tsv > q1_copies_categories2.tsv
summ(){ gawk -F'\t' -v OFS='\t' -v lab="$1" '{n++; if($2=="NA"){na++} else {v=$2; if(v==0)z++; if(v>=1&&v<10)a++; if(v>=10&&v<100)b++; if(v>=100&&v<1000)c++; if(v>=1000)d++}; if($4>0)s++} END{printf "%s n=%d | all flanks are satellite: %d | non-sat flank max hits: 0:%d 1-9:%d 10-99:%d 100-999:%d >=1000:%d | copies with >=1 satellite flank: %d\n",lab,n,na,z,a,b,c,d,s}'; }
awk -F'\t' '$1 ~ /^RND_/' copy_nonsat_flank.tsv | summ "random pseudo-copies"
gawk -F'\t' 'FILENAME ~ /sel.tsv/{g[$1]=$3;next} ($1 in g)&&g[$1]=="noTRF"' sel.tsv copy_nonsat_flank.tsv | summ "noTRF"
gawk -F'\t' 'FILENAME ~ /sel.tsv/{g[$1]=$3;next} ($1 in g)&&g[$1]=="tandemTRF"' sel.tsv copy_nonsat_flank.tsv | summ "tandemTRF"
echo "== noTRF by category x flank context (nonsat max: none/uniqueish<10 ; 10-999 ; >=1000 ; both flanks satellite)"
gawk -F'\t' '$2=="noTRF"{c=$16; v=$17; k=(v=="NA")?"bothSat":(v<10)?"nonsat<10":(v<1000)?"nonsat10-999":"nonsat>=1000"; n[c" | "k]++} END{for(x in n)print x,n[x]}' q1_copies_categories2.tsv | sort
echo DONE
