#!/bin/bash
#SBATCH -J q4flank
#SBATCH -c 8
#SBATCH --mem=24G
#SBATCH -t 04:00:00
#SBATCH -o /scratch/sk4386/molly_final/s22/q4/q1_flank.%j.log
set -euo pipefail
trap 'echo ERR line $LINENO >&2' ERR
export PATH=/scratch/sk4386/envs/satwf/bin:/home/sk4386/.conda/envs/bioinfo/bin:/scratch/sk4386/envs/molly/bin:$PATH LC_ALL=C TMPDIR=/scratch/sk4386/molly_final/s22/tmp
O=/scratch/sk4386/molly_final/run_loci_s22/outside
W=/scratch/sk4386/molly_final/s22/q4/q1
mkdir -p $W/db; cd $W
G=/scratch/sk4386/molly_final/run_loci_s22/tables/genomes.tsv
# 1. selected copies: all noTRF + 1000 random tandem-TRF controls
gawk -F'\t' -v OFS='\t' 'BEGIN{srand(7)} NR==1{for(i=1;i<=NF;i++)h[$i]=i;next}
 {p=$h["trf_period"]; if(p=="NA"||p==""){print $1,$h["copy"],"noTRF"} else {r=p/$h["mono"];k=int(r+0.5); if(k>=1 && r-k<0.1 && k-r<0.1 && rand()<1000/3006) print $1,$h["copy"],"tandemTRF"}}' $O/copies.tsv > sel.tsv
cut -f3 sel.tsv | sort | uniq -c
# 2. flanks (200 bp nearest the copy) from the alignment views; header carries contig:start-end|strand
gawk -F'\t' 'NR==FNR{g[$1]=$2;next} {print $1}' $G sel.tsv >/dev/null
gawk -F'\t' 'BEGIN{OFS="\t"} FILENAME==ARGV[1]{grp[$1]=$3;asm[$1]=$2;next}
 {id=$1}
 END{}' sel.tsv /dev/null
: > flanks_all.tsv
awk -F'\t' '{print "'$O'/views/aln/" $1 ".fa"}' sel.tsv > files.lst
xargs -a files.lst gawk -v OFS='\t' '
 FNR==1{n=0} {n++}
 n==3{h=$0}
 n==4{s=$0; split(h,a,"|"); id=substr(a[1],2); loc=a[3]; 
   match(s,/^[a-z]*/); L=substr(s,1,RLENGTH); nl=RLENGTH
   match(s,/[a-z]*$/); R=substr(s,RSTART); 
   gsub(/-/,"",L); gsub(/-/,"",R)
   if(length(L)>=100) print id"|L", loc, a[4], toupper(substr(L,length(L)-199>0?length(L)-199:1))
   if(length(R)>=100) print id"|R", loc, a[4], toupper(substr(R,1,200))}' > flanks_all.tsv
wc -l flanks_all.tsv
# 3. random controls: 2000 windows (200 bp) from the four genomes, proportional to the number of selected copies; random subset of selected copy asm proportions
gawk -F'\t' 'NR==FNR{n[$2]++;next} {print}' sel.tsv $G > /dev/null
for a in lat mex Flat Fmex; do
  gf=$(awk -F'\t' -v a=$a '$1==a{print $2}' $G)
  gawk -v a=$a -v N=500 'BEGIN{srand(11+length(a))} {L[NR]=$2;C[NR]=$1;T+=$2} END{for(i=1;i<=N;){r=int(rand()*T);for(j=1;j<=NR;j++){if(r<L[j])break;r-=L[j]} if(r+200<=L[j]){printf "%s:%d-%d\n",C[j],r+1,r+200; i++}}}' $gf.fai > rand_$a.reg
  xargs -a rand_$a.reg samtools faidx $gf | gawk -v a=$a '/^>/{id="RND_"a"_"(++n)"|L"; loc=substr($0,2); next} {s=toupper($0); print id"\t"loc"\t.\t"s}' >> flanks_rand.tsv
done
cat flanks_all.tsv flanks_rand.tsv > flanks_every.tsv
# 4. per assembly blast
for a in lat mex Flat Fmex; do
  gf=$(awk -F'\t' -v a=$a '$1==a{print $2}' $G)
  [ -s db/$a.nsq ] || [ -s db/$a.00.nsq ] || makeblastdb -in $gf -dbtype nucl -out db/$a -max_file_sz 3GB >/dev/null
  # flank ids: SFlat00001 -> assembly of the id via sel.tsv; random ones via name
  gawk -F'\t' -v a=$a 'NR==FNR{if($2==a)ok[$1]=1;next} {split($1,b,"|"); if((b[1] in ok)|| index(b[1],"RND_"a"_")==1) print ">"$1"\n"$4}' sel.tsv flanks_every.tsv > q_$a.fa
  echo $a $(grep -c '>' q_$a.fa)
  blastn -task blastn -query q_$a.fa -db db/$a -evalue 1e-5 -num_threads 8 -max_target_seqs 20000 -outfmt '6 qseqid sseqid pident length qstart qend sstart send evalue bitscore' -out hits_$a.tsv
done
echo DONE
