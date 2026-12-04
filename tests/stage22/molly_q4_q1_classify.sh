#!/bin/bash
#SBATCH -J q4cls
#SBATCH -c 1
#SBATCH --mem=8G
#SBATCH -t 01:00:00
#SBATCH -o /scratch/sk4386/molly_final/s22/q4/q1_classify.%j.log
set -euo pipefail
trap 'echo ERR line $LINENO >&2' ERR
export LC_ALL=C TMPDIR=/scratch/sk4386/molly_final/s22/tmp
O=/scratch/sk4386/molly_final/run_loci_s22/outside
cd /scratch/sk4386/molly_final/s22/q4/q1
# per-flank count of blast hits (length>=100, pident>=75) outside +-400 bp of the own locus
cat hits_lat.tsv hits_mex.tsv hits_Flat.tsv hits_Fmex.tsv | gawk -F'\t' -v OFS='\t' '
 FILENAME=="flanks_every.tsv"{next}
 BEGIN{while((getline l < "flanks_every.tsv")>0){split(l,a,"\t"); id=a[1]; loc=a[2]; i=match(loc,/:[0-9]+-[0-9]+$/); c[id]=substr(loc,1,i-1); split(substr(loc,i+1),b,"-"); s[id]=b[1]; e[id]=b[2]; cnt[id]=0}}
 {if($4<100||$3<75)next; q=$1; lo=$7<$8?$7:$8; hi=$7<$8?$8:$7; if($2==c[q] && hi>=s[q]-400 && lo<=e[q]+400)next; cnt[q]++}
 END{for(q in cnt)print q,cnt[q]}' > flank_counts.tsv
wc -l flank_counts.tsv
# neighbour gap (any family, same assembly+contig) from copies.tsv
gawk -F'\t' -v OFS='\t' 'NR==1{for(i=1;i<=NF;i++)h[$i]=i;next}{k=$h["copy"]"|"$h["contig"]; n[k]++; idx=n[k]; S[k,idx]=$h["start0"]; E[k,idx]=$h["end"]; I[k,idx]=$1}
 END{for(k in n){m=n[k]; for(i=1;i<=m;i++){best=1e12; for(j=1;j<=m;j++){if(i==j)continue; g=S[k,i]>=E[k,j]?S[k,i]-E[k,j]:(S[k,j]>=E[k,i]?S[k,j]-E[k,i]:0); if(g<best)best=g} print I[k,i],best}}}' $O/copies.tsv > neighbour_gap.tsv
# random pseudo-copies: pair RND_<asm>_(2k-1) and _(2k), max of the pair
gawk -F' ' '$1~/^RND_/{split($1,a,"|");split(a[1],b,"_"); k=int((b[3]+1)/2); id=b[2]"_"k; if($2>m[id])m[id]=$2; seen[id]=1} END{for(i in seen)print i,m[i]+0}' flank_counts.tsv > rand_pair_counts.tsv
sort -k2,2n rand_pair_counts.tsv | gawk '{v[NR]=$2} END{print "random pseudo-copies",NR,"p50",v[int(NR*.5)],"p90",v[int(NR*.9)],"p95",v[int(NR*.95)],"p99",v[int(NR*.99)]}' | tee rand_summary.txt
K=$(gawk '{v[NR]=$2} END{print v[int(NR*.95)]+1}' <(sort -k2,2n rand_pair_counts.tsv))
echo "K (flank-repeat if max flank count >= K) = $K"
# per-copy table
gawk -F'\t' -v OFS='\t' -v K=$K '
 FILENAME ~ /flank_counts/{split($0,a," "); split(a[1],b,"|"); if(b[2]=="L")L[b[1]]=a[2]; else R[b[1]]=a[2]; next}
 FILENAME ~ /neighbour_gap/{split($0,a," ");gap[a[1]]=a[2];next}
 FILENAME ~ /sel.tsv/{grp[$1]=$3;next}
 FNR==1{for(i=1;i<=NF;i++)h[$i]=i; print "id","group","copy","family","len","n_mono","n_hits","pid","bits","margin","class","gap_to_neighbour","flankL","flankR","maxflank","category"; next}
 ($1 in grp){id=$1; fl=((id in L)?L[id]:-1); fr=((id in R)?R[id]:-1); mx=fl>fr?fl:fr; d=$h["bits"]-$h["second_bits"]; cl=$h["class"]; nm=$h["n_mono"];
  if(cl!="dispersed")cat="C1_next_to_catalogued_array";
  else if(gap[id]<=2000)cat="C2_in_cluster_of_outside_copies(<=2kb)";
  else if(mx>=K)cat="C3_isolated_repeat_flanks";
  else if(nm>=1.5)cat="C4a_isolated_unique_flanks_>=1.5_monomers";
  else cat="C4b_isolated_unique_flanks_<1.5_monomers";
  print id,grp[id],$h["copy"],$h["family"],$h["len"],nm,$h["n_hits"],$h["pid"],$h["bits"],d,cl,gap[id],fl,fr,mx,cat}' flank_counts.tsv neighbour_gap.tsv sel.tsv $O/copies.tsv > q1_copies_categories.tsv
for g in noTRF tandemTRF; do echo "== $g"; gawk -F'\t' -v g=$g '$2==g{n[$16]++;t++} END{for(k in n)printf "%s\t%d\t%.1f%%\n",k,n[k],100*n[k]/t; print "total",t}' q1_copies_categories.tsv | sort; done
echo "== noTRF within C4a/C4b/C3: median bits, pid, n_mono, weak (bits<100 or margin<30)"
gawk -F'\t' '$2=="noTRF"{c=$16; n[c]++; b[c]+=$9; p[c]+=$8; m[c]+=$6; if($9<100||$10<30)w[c]++} END{for(c in n)printf "%s n=%d mean_bits=%.1f mean_pid=%.1f mean_nmono=%.2f weak=%d\n",c,n[c],b[c]/n[c],p[c]/n[c],m[c]/n[c],w[c]}' q1_copies_categories.tsv | sort
echo "== flank count distribution (per-copy max flank): noTRF vs tandemTRF"
for g in noTRF tandemTRF; do gawk -F'\t' -v g=$g '$2==g&&$15>=0{v[++n]=$15} END{asort(v);printf "%s n=%d p50=%d p75=%d p90=%d p95=%d frac>=K=",g,n,v[int(n*.5)],v[int(n*.75)],v[int(n*.9)],v[int(n*.95)]; c=0;for(i=1;i<=n;i++)if(v[i]>='$K')c++; printf "%.3f\n",c/n}' q1_copies_categories.tsv; done
gawk -v K=$K '{if($2>=K)c++} END{printf "random pseudo-copies frac>=K= %.3f (n=%d)\n",c/NR,NR}' rand_pair_counts.tsv
echo DONE
