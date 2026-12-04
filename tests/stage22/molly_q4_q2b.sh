#!/bin/bash
#SBATCH -J q4mg18b
#SBATCH -c 1
#SBATCH --mem=4G
#SBATCH -t 01:00:00
#SBATCH -o /scratch/sk4386/molly_final/s22/q4/q2b.%j.log
set -euo pipefail
trap 'echo ERR line $LINENO >&2' ERR
export PATH=/scratch/sk4386/envs/satwf/bin:/home/sk4386/.conda/envs/bioinfo/bin:/scratch/sk4386/envs/molly/bin:$PATH LC_ALL=C TMPDIR=/scratch/sk4386/molly_final/s22/tmp
cd /scratch/sk4386/molly_final/s22/q4/q2
# identity over columns where BOTH have a base (rotation-robust); pairs with overlap < 25 skipped
cat > stats2.awk <<'AWK'
function ident(a,b,  i,m,t,ca,cb){m=0;t=0;for(i=1;i<=L;i++){ca=substr(a,i,1);cb=substr(b,i,1);if(ca=="-"||cb=="-")continue;t++;if(ca==cb)m++} ov=t; return t>=25?m/t:-1}
/^>/{k++;next}{sq[k]=sq[k] $0}
END{L=length(sq[1]);n=k;nm3=n-3
 al="";for(i=1;i<=L;i++){delete cnt;gp=0;for(j=4;j<=n;j++){c=substr(sq[j],i,1);if(c=="-")gp++;else cnt[c]++} if(gp*2>nm3){al=al "-";continue};best="";bv=-1;for(c in cnt)if(cnt[c]>bv){bv=cnt[c];best=c} al=al best}
 for(j=4;j<=n;j++){x=ident(sq[j],sq[S+1]); if(x>=0){sr+=x;nr++; if(x>=0.9)h90r++}; y=ident(sq[j],al); if(y>=0){sc+=y;nc++; if(y>=0.9)h90c++; if(x>=0&&y>x)cl++}}
 M=nm3<250?nm3:250;pm=0;np=0;for(a=4;a<4+M;a++)for(b=a+1;b<4+M;b++){x=ident(sq[a],sq[b]);if(x>=0){pm+=x;np++}}
 printf "%s\t%d\t%.3f\t%.3f\t%.3f\t%.3f\t%.3f\t%.3f\t%.3f\t%.3f\n",G,nm3,nr?sr/nr:0,nc?sc/nc:0,np?pm/np:0,nc?h90r/nc:0,nc?h90c/nc:0,nr?cl/nr:0,ident(al,sq[S+1]),0}
AWK
echo -e "set\tn\tid_to_MG18_subunit\tid_to_own_consensus\tmutual_pair_id\tfrac_ge90_MG18\tfrac_ge90_own\tfrac_closer_to_own\tcons_vs_MG18_subunit\tx" > q2b_stats.tsv
for g in low mid75 mid80 high; do for s in 0 1 2; do
  gawk -v G=${g}_sub$s -v S=$s -f stats2.awk aln_${g}_$s.fa >> q2b_stats.tsv
done; done
# local-alignment identities between unit consensuses and MG18 sub-units
gawk -F'\t' 'NR>1{print ">"$1"\n"$14}' q2_stats.tsv > cons_groups.fa
cat refs.fa cons_groups.fa > allunits.fa
ssearch36 -n -z 3 -E 1000 -m 8C allunits.fa allunits.fa | gawk -F'\t' '!/^#/ && $1!=$2 {print $1,$2,$3,$4,$12}' OFS='\t' > units_allvsall.tsv
echo DONE
