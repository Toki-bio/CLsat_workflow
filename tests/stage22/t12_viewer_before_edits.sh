#!/bin/bash
#SBATCH -J s22_view1 -c 8 --mem=16G -t 4:00:00 -o /scratch/sk4386/satpipe_final/stage22_test/t12.%j.out
# same viewer build with the code before the stage-22 viewer edits (ccfb137), into viewer1
set -euo pipefail
B=/scratch/sk4386/satpipe_final; T=$B/stage22_test; cd $T || exit 1
REPO=$T/repo_ccfb137; NEW=$T/run_gb_v2_view0
export PATH=$REPO/bin:/scratch/sk4386/envs/satwf/bin:/home/sk4386/.conda/envs/bioinfo/bin:$PATH TMPDIR=$T/tmp
until grep -q T11_DONE $T/t11.*.out 2>/dev/null || grep -q 'ERR line' $T/t11.*.out 2>/dev/null; do sleep 30; done
satpipe viewer "$NEW" --out "$T/viewer1"
n=0; d=0
for f in $(cd "$T/viewer1" && find . -type f | sort); do n=$((n+1)); cmp -s "$T/viewer1/$f" "$T/viewer0/$f" || { d=$((d+1)); echo "DIFFER $f"; }; done
echo "viewer1 vs viewer0 files: $n, differ: $d"
echo T12_DONE
