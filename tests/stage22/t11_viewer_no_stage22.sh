#!/bin/bash
#SBATCH -J s22_view0 -c 8 --mem=16G -t 4:00:00 -o /scratch/sk4386/satpipe_final/stage22_test/t11.%j.out
# viewer without stage-22 output: must equal run_gb_v2/viewer except index.html
set -euo pipefail
trap 'echo "ERR line $LINENO" >&2' ERR
B=/scratch/sk4386/satpipe_final; T=$B/stage22_test; cd $T || exit 1
REPO=/scratch/sk4386/satpipe_final/stage22_test/repo_29c9772; OLD=$B/run_gb_v2; NEW=$T/run_gb_v2_view0
export PATH=$REPO/bin:/scratch/sk4386/envs/satwf/bin:/home/sk4386/.conda/envs/bioinfo/bin:$PATH TMPDIR=$T/tmp
test ! -e "$NEW" || { echo "FATAL: $NEW exists"; exit 1; }
cp -al "$OLD" "$NEW"
cp --remove-destination "$OLD/manifest.json" "$NEW/manifest.json"
rm -rf "$NEW/logs" "$NEW/viewer" "$NEW/viewer_flankscan"; cp -a "$OLD/logs" "$NEW/logs"; cp -a "$OLD/viewer_flankscan" "$NEW/viewer_flankscan"
satpipe viewer "$NEW" --out "$T/viewer0"
n=0; d=0
for f in $(cd "$OLD/viewer" && find . -type f | sort); do n=$((n+1)); cmp -s "$OLD/viewer/$f" "$T/viewer0/$f" || { d=$((d+1)); echo "DIFFER $f"; }; done
echo "viewer files: $n, differ: $d"
(cd "$T/viewer0" && find . -type f | sort) > new.list; (cd "$OLD/viewer" && find . -type f | sort) > old.list; comm -3 old.list new.list | head
echo T11_DONE
