#!/bin/bash
#SBATCH -J solo_views -c 4 --mem=32G -t 1:00:00 -o /scratch/sk4386/satpipe_final/solos/views/views.%j.out
set -euo pipefail
cd /scratch/sk4386/satpipe_final/solos/views || exit 1
export PATH=/home/sk4386/.conda/envs/bioinfo/bin:/scratch/sk4386/envs/satwf/bin:$PATH
export TMPDIR=/scratch/sk4386/satpipe_final/solos/tmp
cp /scratch/sk4386/satpipe_final/run_gb/tables/genomes.tsv .
cp /scratch/sk4386/satpipe_final/fig1b_rotated.fasta cons.fa
grep -c ">" cons.fa
python3 build_views.py
ls aln | wc -l; ls orth
echo VIEWS_DONE
