#!/bin/bash
#SBATCH -p core -c 8 --mem=16G -t 4:00:00 -J s22copies -o /scratch/sk4386/satpipe_final/stage22_test/t2.%j.out
set -euo pipefail
T=/scratch/sk4386/satpipe_final/stage22_test
cd $T || exit 1
export PATH=/home/sk4386/.conda/envs/bioinfo/bin:/scratch/sk4386/envs/satwf/bin:$PATH
export TMPDIR=$T/tmp; mkdir -p $TMPDIR
RUN=/scratch/sk4386/satpipe_final/run_gb_v2
: > trf_list.tsv
while IFS=$'\t' read -r c g; do
  echo -e "$c\t$RUN/trf/$c.dat" >> trf_list.tsv
  for q in "$RUN/large/$c"/*/scaf.trf.dedup.dat; do [[ -e "$q" ]] && echo -e "$c\t$q" >> trf_list.tsv; done
done < /scratch/sk4386/satpipe_final/run_gb/tables/genomes.tsv
THREADS=8 bash stages/outside_copies.sh /scratch/sk4386/satpipe_final/run_gb/tables/genomes.tsv $RUN/tables/families.tsv \
  /scratch/sk4386/satpipe_final/run_gb/tables/subx /scratch/sk4386/satpipe_final/solos/res/full /scratch/sk4386/satpipe_final/solos/q trf_list.tsv copies
O=/scratch/sk4386/satpipe_final/solos/res/full/copies/clusters_all.tsv
if cmp -s copies/clusters_all.tsv $O; then echo "CLUSTERS IDENTICAL"; else echo "CLUSTERS DIFFER"; diff <(sort copies/clusters_all.tsv) <(sort $O) | head -20; fi
echo T2_DONE
