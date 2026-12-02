#!/bin/bash
#SBATCH -p core -c 24 --mem=32G -t 3:00:00 -J s22search -o /scratch/sk4386/satpipe_final/stage22_test/t7.%j.out
set -euo pipefail
T=/scratch/sk4386/satpipe_final/stage22_test; cd $T || exit 1
export PATH=/home/sk4386/.conda/envs/bioinfo/bin:/scratch/sk4386/envs/satwf/bin:/home/sk4386/bin/SINEderella-dev:$PATH
export TMPDIR=$T/tmp LC_ALL=C
S=/scratch/sk4386/satpipe_final/solos
LM=/scratch/sk4386/satpipe_final/run_gb_v2/regions/locus_master.tsv
GT=/scratch/sk4386/satpipe_final/run_gb/tables/genomes.tsv
rm -rf s7 s7toy
# 1) toy contigs of the one-off (res/toy/val.genome), real CLsat1x2 only
mkdir -p q7; cp $S/q/CLsat?x2.fa q7/
CT=$(cut -f1 $S/res/toy/val.genome | tr '\n' ' ')
CONTIGS="$CT" bash stages/outside_search.sh val "$(gawk -F'\t' '$1=="val"{print $2}' $GT)" $LM q7 s7toy
for f in $S/res/toy/val.CLsat*x2.bed; do b=$(basename $f); cmp -s $f s7toy/$b && echo "TOY $b IDENTICAL" || echo "TOY $b DIFFER $(wc -l < $f) $(wc -l < s7toy/$b 2>/dev/null)"; done
# 2) whole unn genome, 4 real queries
bash stages/outside_search.sh unn "$(gawk -F'\t' '$1=="unn"{print $2}' $GT)" $LM q7 s7
for q in CLsat1x2 CLsat2x2 CLsat3x2 CLsat4x2; do cmp -s $S/res/full/unn.$q.bed s7/unn.$q.bed && echo "FULL unn $q IDENTICAL" || echo "FULL unn $q DIFFER $(wc -l < $S/res/full/unn.$q.bed) $(wc -l < s7/unn.$q.bed)"; done
cmp -s $S/res/full/unn.loci.bed s7/unn.loci.bed && echo "loci.bed IDENTICAL"
echo T7_DONE
