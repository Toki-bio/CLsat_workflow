#!/bin/bash
#SBATCH -J s22_fix2 -c 8 --mem=32G -t 6:00:00 -o /scratch/sk4386/satpipe_final/stage22_test/t15.%j.out
# Stage 22 audit fixes, part 2 (2026-12-03):
#  C. viewer of run_gb_v2 WITHOUT stage-22 output, fixed code, on a fresh hard-linked copy (t13's run_gb_v2_view0 had
#     gained an outside/ folder), vs run_gb_v2/viewer: only index.html may differ (as t11).
#  D. outside_views.py of the fixed commit on the rerun's inputs vs the final run's views/ (byte for byte).
#  E. viewer of the rerun with the fixed commit vs t13_viewer_old: only index.html and run_name may differ.
# Usage: sbatch t15_views_viewer0.sh <fixed_commit>
set -euo pipefail
trap 'echo "ERR line $LINENO" >&2' ERR
FIX=$1
B=/scratch/sk4386/satpipe_final; T=$B/stage22_test; cd "$T" || exit 1
REPO=$T/repo_$FIX; OLDS=$T/run_gb_v2_s22; NEW=$T/run_gb_v2_s22b; V0=$T/run_gb_v2_view1
export PATH=$REPO/bin:/scratch/sk4386/envs/satwf/bin:/home/sk4386/.conda/envs/bioinfo/bin:/scratch/sk4386/envs/molly/bin:$PATH
export TMPDIR=$T/tmp LC_ALL=C
test -d "$REPO" || git clone -q https://github.com/Toki-bio/CLsat_workflow.git "$REPO"
(cd "$REPO" && git fetch -q origin && git checkout -q "$FIX")
(cd "$B/run_gb_v2" && find . -type f ! -path './logs/*' -print0 | sort -z | xargs -0 md5sum) > t15_gbv2.before
# C
test ! -e "$V0" || { echo "FATAL: $V0 exists"; exit 1; }
cp -al "$B/run_gb_v2" "$V0"
cp --remove-destination "$B/run_gb_v2/manifest.json" "$V0/manifest.json"
rm -rf "$V0/logs" "$V0/viewer" "$V0/viewer_flankscan"; cp -a "$B/run_gb_v2/logs" "$V0/logs"; cp -a "$B/run_gb_v2/viewer_flankscan" "$V0/viewer_flankscan"
test ! -e "$V0/outside" || { echo "FATAL: run_gb_v2 has outside/"; exit 1; }
rm -rf "$T/t15_viewer0"
satpipe viewer "$V0" --out "$T/t15_viewer0"
n=0; d=0
for f in $(cd "$B/run_gb_v2/viewer" && find . -type f | sort); do n=$((n+1)); cmp -s "$B/run_gb_v2/viewer/$f" "$T/t15_viewer0/$f" || { d=$((d+1)); echo "C DIFFER $f"; }; done
echo "C. viewer files: $n, differ: $d; only in one: $(comm -3 <(cd "$B/run_gb_v2/viewer" && find . -type f | sort) <(cd "$T/t15_viewer0" && find . -type f | sort) | wc -l)"
# D
O=$NEW/outside; rm -rf "$T/t15_views"
python3 "$REPO/satpipe/stages/08_outside/outside_views.py" --copies "$O/copies.tsv" --positions "$O/positions.tsv" --trace "$O/trace" \
    --genomes "$NEW/tables/genomes.tsv" --subx "$NEW/anchored/subfamilies.anchored.fa" --families "$NEW/tables/families.tsv" \
    --out "$T/t15_views" --flank-class "$O/ortho/flank_class.tsv"
n=0; d=0
for f in $(cd "$OLDS/outside/views" && find . -type f | sort); do n=$((n+1)); cmp -s "$OLDS/outside/views/$f" "$T/t15_views/$f" || { d=$((d+1)); echo "D DIFFER $f"; }; done
echo "D. views files: $n, differ: $d; only in one: $(comm -3 <(cd "$OLDS/outside/views" && find . -type f | sort) <(cd "$T/t15_views" && find . -type f | sort) | wc -l)"
# E
rm -rf "$T/t15_viewer_new"; rm -rf "$NEW/viewer_flankscan"; cp -a "$OLDS/viewer_flankscan" "$NEW/viewer_flankscan"
satpipe viewer "$NEW" --out "$T/t15_viewer_new"
n=0; d=0
for f in $(cd "$T/t13_viewer_old" && find . -type f | sort); do n=$((n+1)); cmp -s "$T/t13_viewer_old/$f" "$T/t15_viewer_new/$f" || { d=$((d+1)); echo "E DIFFER $f"; }; done
echo "E. viewer files: $n, differ: $d"
diff "$T/t13_viewer_old/index.html" "$T/t15_viewer_new/index.html" | head -6 || true   # a difference is expected here
(cd "$B/run_gb_v2" && find . -type f ! -path './logs/*' -print0 | sort -z | xargs -0 md5sum) > t15_gbv2.after
cmp t15_gbv2.before t15_gbv2.after && echo "run_gb_v2 untouched"
echo T15_DONE
