#!/bin/bash
#SBATCH -p core -c 16 --mem=16G -t 3:00:00 -J s22strand -o /scratch/sk4386/satpipe_final/stage22_test/t9.%j.out
set -euo pipefail
T=/scratch/sk4386/satpipe_final/stage22_test; cd $T || exit 1
export PATH=/home/sk4386/.conda/envs/bioinfo/bin:/scratch/sk4386/envs/satwf/bin:$PATH TMPDIR=$T/tmp LC_ALL=C
THREADS=16 bash stages/outside_strand.sh scan_all.tsv /scratch/sk4386/satpipe_final/run_gb/tables/genomes.tsv /scratch/sk4386/satpipe_final/solos/q /scratch/sk4386/satpipe_final/run_gb_v2/tables/families.tsv s9
# one-off junctions: locus asm pos left right (left/right "n strand fam")
cmp <(cut -f1,2,3 junctions_oneoff.tsv | sort) <(cut -f1,2,4 s9/junctions.tsv | sort) && echo "JUNCTIONS (locus,asm,pos) IDENTICAL" || { echo "JUNCTIONS DIFFER"; diff <(cut -f1,2,3 junctions_oneoff.tsv | sort) <(cut -f1,2,4 s9/junctions.tsv | sort) | head; }
cmp <(cut -f4,5 junctions_oneoff.tsv | sort) <(cut -f5,6 s9/junctions.tsv | sort) && echo "RUN LABELS IDENTICAL" || echo "RUN LABELS DIFFER"
echo T9_DONE
