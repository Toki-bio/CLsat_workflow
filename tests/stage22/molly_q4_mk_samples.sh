#!/bin/bash
#SBATCH -J q4smp
#SBATCH -c 1
#SBATCH --mem=4G
#SBATCH -t 00:30:00
#SBATCH -o /scratch/sk4386/molly_final/s22/q4/mk_samples.%j.log
set -euo pipefail
trap 'echo ERR line $LINENO >&2' ERR
export PATH=/scratch/sk4386/envs/satwf/bin:/home/sk4386/.conda/envs/bioinfo/bin:/scratch/sk4386/envs/molly/bin:$PATH LC_ALL=C TMPDIR=/scratch/sk4386/molly_final/s22/tmp
cd /scratch/sk4386/molly_final/s22/q4
C=q1/q1_copies_categories2.tsv
pick(){ gawk -F'\t' -v fam=$1 -v cat=$2 -v n=$3 -v g=${4:-noTRF} '$2==g&&$4==fam&&$16 ~ "^"cat&&$5>=150&&$5<=450{print $1; if(++k>=n)exit}' $C; }
ids1=$( (pick MG03 C1 2; pick MG03 C2 2; pick MG03 C3 2; pick MG03 C4a 2; pick MG03 C4b 2) | tr '\n' ' ')
echo Q1 MG03 $ids1
bash build_aln.sh samples/q4_Q1_MG03_noTRF_by_category.fa MG03 $ids1
ids2=$( (pick MG14 C2 2; pick MG14 C3 2; pick MG14 C4a 3; pick MG14 C4b 3) | tr '\n' ' ')
echo Q1 MG14 $ids2
bash build_aln.sh samples/q4_Q1_MG14_noTRF_by_category.fa MG14 $ids2
# Q2 copies: 5 low (<75) with TRF 41, 2 high
low=$(gawk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[$i]=i;next} $h["family"]=="MG18"&&$h["pid"]<75&&$h["trf_period"]==41&&$h["len"]>=240&&$h["len"]<=330{print $1; if(++k>=6)exit}' /scratch/sk4386/molly_final/run_loci_s22/outside/copies.tsv | tr '\n' ' ')
high=$(gawk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[$i]=i;next} $h["family"]=="MG18"&&$h["pid"]>=90&&$h["len"]<=400{print $1; if(++k>=3)exit}' /scratch/sk4386/molly_final/run_loci_s22/outside/copies.tsv | tr '\n' ' ')
echo Q2 low $low high $high
bash build_aln.sh samples/q4_Q2_MG18_low_vs_high_copies.fa MG18 $high $low
# Q2 41-bp units: 12 low (sub1) + 4+4+4 high (sub0..2) + MG18 sub-units + group consensus
{ cat q2/refs.fa; for s in 0 1 2; do gawk -v s=$s 'BEGIN{n=0} /^>/{if(n>=4)exit; n++} {print}' <(awk 'NR>1' q2/set_high_$s.fa | gawk "/^>/{sub(/^>/,\">high_s${s}_\")}1") ; done
  gawk '/^>/{if(n>=12)exit;n++;sub(/^>/,">low_s1_")} {print}' q2/set_low_1.fa
  gawk -F'\t' 'NR>1&&($1=="low_sub1"||$1=="high_sub0"){print ">consensus_"$1"\n"$14}' q2/q2_stats.tsv; } | gawk '/^>/{print;next}{print toupper($0)}' > units_in.fa
mafft --thread 1 --quiet --inputorder units_in.fa > samples/q4_Q2_MG18_41bp_units.fa
echo DONE
