#!/bin/bash
#SBATCH -J views_port -p core -c 4 --mem=16G -t 2:00:00 -o /scratch/sk4386/satpipe_final/stage22_test/views_port/run.%j.out
# Full run of outside_views.py on the one-off inputs (Monsoon), for the byte comparison with CLsat-viewer/solos.
# Inputs: stage22_test/classified.tsv (stage-22 classify of the one-off clusters), solos/views/solo_positions.tsv
# (input of the one-off build_views.py), trace folder from the KIT one-off (uploaded trace.tgz), run_gb genomes,
# run_gb_v2 anchored sub-subfamily consensuses (stage 21), run_gb_v2 families, one-off flank classes (uploaded). Writes only in stage22_test/views_port/.
set -euo pipefail
trap 'echo "ERROR line $LINENO" >&2' ERR
W=/scratch/sk4386/satpipe_final/stage22_test/views_port
cd "$W" || exit 1
B=/scratch/sk4386/satpipe_final
export PATH=/home/sk4386/.conda/envs/bioinfo/bin:/scratch/sk4386/envs/satwf/bin:$PATH
export TMPDIR=$W/tmp; mkdir -p "$TMPDIR"
PY=/home/sk4386/.conda/envs/bioinfo/bin/python3
echo "mafft $(mafft --version 2>&1 | head -1)  samtools $(samtools --version | head -1)  python $($PY --version)"
rm -rf trace views; mkdir trace; tar xzf trace.tgz -C trace
# the run's anchored consensuses against the one-off cons.fa: same names and sequences?
norm() { gawk '{ sub(/\r$/, "") } /^>/ { n = substr($1, 2); next } { s[n] = s[n] toupper($0) } END { for (k in s) print k "\t" s[k] }' "$1" | sort; }
if cmp -s <(norm $B/run_gb_v2/anchored/subfamilies.anchored.fa) <(norm $B/solos/views/cons.fa); then
  echo "subfamilies.anchored.fa = one-off cons.fa (names and sequences)"; else echo "subfamilies.anchored.fa DIFFERS from one-off cons.fa"; fi
date
$PY outside_views.py --copies $B/stage22_test/classified.tsv --positions $B/solos/views/solo_positions.tsv \
    --trace trace --genomes $B/run_gb/tables/genomes.tsv --subx $B/run_gb_v2/anchored/subfamilies.anchored.fa \
    --families $B/run_gb_v2/tables/families.tsv --out views --flank-class flank_class.tsv
date
tar czf views_out.tgz views
echo VIEWS_PORT_DONE
