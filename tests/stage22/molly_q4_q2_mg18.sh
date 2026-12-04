#!/bin/bash
#SBATCH -J q4mg18
#SBATCH -c 2
#SBATCH --mem=8G
#SBATCH -t 02:00:00
#SBATCH -o /scratch/sk4386/molly_final/s22/q4/q2_mg18.%j.log
set -euo pipefail
trap 'echo ERR line $LINENO >&2' ERR
export PATH=/scratch/sk4386/envs/satwf/bin:/home/sk4386/.conda/envs/bioinfo/bin:/scratch/sk4386/envs/molly/bin:$PATH LC_ALL=C TMPDIR=/scratch/sk4386/molly_final/s22/tmp
O=/scratch/sk4386/molly_final/run_loci_s22/outside
F=/scratch/sk4386/molly_final/s22/molly_family_consensuses.fa
W=/scratch/sk4386/molly_final/s22/q4/q2
mkdir -p $W; cd $W
# MG18 consensus + its 3 sub-units
gawk '/^>/{p=($1==">MG18")||($1==">MG18_consensus"); next} p{s=s $0} END{print length(s) > "/dev/stderr"; for(i=0;i<3;i++) print ">R" i "\n" substr(s,i*41+1,41)}' $F > refs.fa
cat refs.fa
# groups
gawk -F'\t' -v OFS='\t' 'NR==1{for(i=1;i<=NF;i++)h[$i]=i;next} $h["family"]=="MG18"{p=$h["pid"]; g=p<75?"low":(p>=90?"high":(p>=80?"mid80":"mid75")); print $1,g,p}' $O/copies.tsv > ids.tsv
cut -f2 ids.tsv | sort | uniq -c
# monomers: copy bases aligned to each 41-column block of the tiled consensus
awk -F'\t' '{print "'$O'/views/aln/" $1 ".fa"}' ids.tsv > files.lst
gawk -F'\t' 'NR==FNR{g[$1]=$2;next} 1' ids.tsv /dev/null
xargs -a files.lst gawk -v OFS='\t' -v IDS=ids.tsv '
 BEGIN{while((getline l < IDS)>0){split(l,a,"\t"); G[a[1]]=a[2]}}
 FNR==1{n=0} {n++}
 n==2{cons=$0}
 n==3{split($0,a,"|"); id=substr(a[1],2)}
 n==4{s=$0; N=length(s); first=0;last=0
   for(i=1;i<=N;i++){c=substr(s,i,1); if(c ~ /[A-Z]/){if(!first)first=i; last=i}}
   delete mon; delete cc; cp=0
   for(i=1;i<=N;i++){ x=substr(cons,i,1)
     if(x!="-"){ b=int(cp/41); cp++; if(i>=first&&i<=last) cc[b]++ } else b=int((cp>0?cp-1:0)/41)
     if(i>=first&&i<=last){ c=substr(s,i,1); if(c!="-") mon[b]=mon[b] toupper(c) } }
   for(b in cc) if(cc[b]==41 && length(mon[b])>=34 && length(mon[b])<=48) print G[id], id, b, b%3, mon[b]}' > monomers.tsv
wc -l monomers.tsv
awk -F'\t' '{n[$1" sub"$4]++} END{for(k in n)print k,n[k]}' monomers.tsv | sort
# per group x subunit: cap 500 random monomers, mafft with the refs, then identities
for g in low mid75 mid80 high; do for s in 0 1 2; do
  gawk -F'\t' -v g=$g -v s=$s 'BEGIN{srand(5)} $1==g&&$4==s{print rand()"\t"$2"_"$3"\t"$5}' monomers.tsv | sort -k1,1 | gawk -F'\t' 'NR<=500{print ">m_"$2"\n"$3}' > set_${g}_$s.fa
  cat refs.fa set_${g}_$s.fa > in_${g}_$s.fa
  mafft --thread 1 --quiet --inputorder in_${g}_$s.fa > aln_${g}_$s.fa
done; done
cat > stats.awk <<'AWK'
function ident(a,b,  i,m,t,ca,cb){m=0;t=0;for(i=1;i<=L;i++){ca=substr(a,i,1);cb=substr(b,i,1);if(ca=="-"&&cb=="-")continue;t++;if(ca==cb)m++}return t?m/t:0}
/^>/{k++;nm[k]=substr($0,2);next}{sq[k]=sq[k] $0}
END{L=length(sq[1]);n=k
 # consensus of monomers (records 4..n)
 cons="";for(i=1;i<=L;i++){delete cnt;gp=0;for(j=4;j<=n;j++){c=substr(sq[j],i,1);if(c=="-")gp++;else cnt[c]++} if(gp*2>n-3)continue;best="";bv=-1;for(c in cnt)if(cnt[c]>bv){bv=cnt[c];best=c} cons=cons best}
 # put consensus in the alignment frame: re-create as gapless string, compare to refs via same columns requires aligned form: rebuild aligned consensus
 al="";for(i=1;i<=L;i++){delete cnt;gp=0;for(j=4;j<=n;j++){c=substr(sq[j],i,1);if(c=="-")gp++;else cnt[c]++} if(gp*2>n-3){al=al "-";continue};best="";bv=-1;for(c in cnt)if(cnt[c]>bv){bv=cnt[c];best=c} al=al best}
 nm3=n-3
 for(j=4;j<=n;j++){ for(r=0;r<3;r++) sr[r]+=ident(sq[j],sq[r+1]); sc+=ident(sq[j],al); closer+=(ident(sq[j],al)>ident(sq[j],sq[S+1])); h90r+=(ident(sq[j],sq[S+1])>=0.9); h90c+=(ident(sq[j],al)>=0.9)}
 # mutual identity on up to 250 monomers
 M=nm3<250?nm3:250;pm=0;np=0;for(a=4;a<4+M;a++)for(b=a+1;b<4+M;b++){pm+=ident(sq[a],sq[b]);np++}
 gsub(/-/,"",cons)
 printf "%s\t%d\t%.3f\t%.3f\t%.3f\t%.3f\t%.3f\t%.3f\t%.3f\t%.3f\t%.3f\t%.3f\t%.3f\t%s\n",G,nm3,sr[0]/nm3,sr[1]/nm3,sr[2]/nm3,sc/nm3,np?pm/np:0,ident(al,sq[1]),ident(al,sq[2]),ident(al,sq[3]),closer/nm3,h90r/nm3,h90c/nm3,cons}
AWK
echo -e "set\tn\tid_R0\tid_R1\tid_R2\tid_own_cons\tmutual\tcons_R0\tcons_R1\tcons_R2\tfrac_closer_to_cons\tfrac90_R\tfrac90_cons\tconsensus" > q2_stats.tsv
for g in low mid75 mid80 high; do for s in 0 1 2; do
  gawk -v G=${g}_sub$s -v S=$s -f stats.awk aln_${g}_$s.fa >> q2_stats.tsv
done; done
# R vs R identities
gawk 'function ident(a,b,  i,m,t){m=0;t=0;for(i=1;i<=length(a);i++){t++;if(substr(a,i,1)==substr(b,i,1))m++}return m/t} /^>/{k++;next}{s[k]=$0} END{print "R0R1",ident(s[1],s[2]),"R0R2",ident(s[1],s[3]),"R1R2",ident(s[2],s[3])}' refs.fa > refs_ident.txt
cat refs_ident.txt
# group consensus vs all family consensuses
gawk -F'\t' 'NR>1{print ">"$1"\n"$14}' q2_stats.tsv > cons_groups.fa
ssearch36 -n -z 3 -E 1000 -m 8C cons_groups.fa $F > cons_vs_families.m8 || true
gawk -F'\t' '!/^#/{print}' cons_vs_families.m8 | sort -k1,1 -k12,12gr | gawk -F'\t' '{n[$1]++; if(n[$1]<=3)print}' > cons_vs_families_top3.tsv
echo DONE
