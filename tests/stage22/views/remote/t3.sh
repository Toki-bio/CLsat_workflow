#!/bin/bash
set -euo pipefail
T=/scratch/sk4386/satpipe_final/stage22_test; cd $T || exit 1
export PATH=/home/sk4386/.conda/envs/bioinfo/bin:/scratch/sk4386/envs/satwf/bin:$PATH
R=/scratch/sk4386/satpipe_final/run_gb_v2/regions
gawk -F'\t' -v OFS='\t' 'FNR==NR { if ($10=="REMOVED") rm[$1]=1; next } ($1 in rm) { print $2,$3,$4,$1,$5 }' $R/hapdup.tsv $R/locus_master.prehapdup.tsv | sort -k1,1 -k2,2n > removed.bed
echo "removed loci: $(wc -l < removed.bed)"
TMPDIR=$T/tmp bash stages/outside_classify.sh copies/clusters_all.tsv removed.bed classified.tsv
