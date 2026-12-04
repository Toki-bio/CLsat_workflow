#!/bin/bash
# usage: build_aln.sh out.fa FAMILY id1 id2 ...   (ids = copies in outside/views/aln; flanks 100 bp each side, degapped and packed to the core alignment)
set -euo pipefail
trap 'echo ERR line $LINENO >&2' ERR
export PATH=/scratch/sk4386/envs/satwf/bin:/home/sk4386/.conda/envs/bioinfo/bin:/scratch/sk4386/envs/molly/bin:$PATH LC_ALL=C TMPDIR=/scratch/sk4386/molly_final/s22/tmp
O=/scratch/sk4386/molly_final/run_loci_s22/outside
out=$1; fam=$2; shift 2
t=$(mktemp -d)
F=/scratch/sk4386/molly_final/s22/molly_family_consensuses.fa
gawk -v f=">$fam" '/^>/{p=($1==f); if(p)print ">"substr(f,2)"_consensus"; next} p' $F > $t/cores.fa
for id in "$@"; do awk 'NR==3||NR==4' $O/views/aln/$id.fa; done | gawk -v T=$t '
 /^>/{split($0,a,"|"); id=substr(a[1],2); hd=$0; next}
 {s=$0; match(s,/[A-Z]/); st=RSTART; en=0; for(i=length(s);i>=1;i--) if(substr(s,i,1) ~ /[A-Z]/){en=i;break}
  core=substr(s,st,en-st+1); gsub(/-/,"",core); L=substr(s,1,st-1); R=substr(s,en+1); gsub(/-/,"",L); gsub(/-/,"",R)
  L=substr(L,length(L)-99>0?length(L)-99:1); R=substr(R,1,100)
  print ">"id"|"a[2]"|"a[3]"|"a[4] "\n" core > T"/cores.fa"; print id"\t"L"\t"R > T"/flanks.tsv"}'
mafft --thread 1 --quiet --adjustdirection --inputorder $t/cores.fa > $t/al.fa
gawk -F'\t' -v T=$t 'BEGIN{while((getline l < (T"/flanks.tsv"))>0){split(l,a,"\t"); LL[a[1]]=a[2]; RR[a[1]]=a[3]}}
 FNR==NR{next}' /dev/null /dev/null
gawk -v T=$t -v OUT=$out '
 BEGIN{while((getline l < (T"/flanks.tsv"))>0){split(l,a,"\t"); LL[a[1]]=a[2]; RR[a[1]]=a[3]}}
 /^>/{k++; nm[k]=substr($0,2); next}{sq[k]=sq[k] $0}
 END{for(i=1;i<=k;i++){split(nm[i],a,"|"); id=a[1]; l=(id in LL)?LL[id]:""; r=(id in RR)?RR[id]:""; if(length(l)>ml)ml=length(l); if(length(r)>mr)mr=length(r)}
  for(i=1;i<=k;i++){split(nm[i],a,"|"); id=a[1]; l=(id in LL)?tolower(LL[id]):""; r=(id in RR)?tolower(RR[id]):"";
   pl=sprintf("%" (ml-length(l)) "s",""); gsub(/ /,"-",pl); pr=sprintf("%" (mr-length(r)) "s",""); gsub(/ /,"-",pr)
   print ">" nm[i] > OUT; print pl l toupper(sq[i]) r pr > OUT}}' $t/al.fa
rm -r $t
echo wrote $out
