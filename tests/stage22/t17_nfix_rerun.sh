#!/bin/bash
#SBATCH -J s22_nfix -c 32 --mem=64G -t 12:00:00 -o /scratch/sk4386/satpipe_final/stage22_test/t17.%j.out
# Owner 2026-12-03: "try rerunning, if result holds drop it". Stage 22 rerun with the shuffled controls made from the
# cleaned consensus (CLsat1 has one N), branch s22-nfix-test, on a copy of the t13 rerun folder (run_gb_v2_s22b, whose
# search/ has resume keys): the real-query searches are reused (same query, same key), every shuffled control is
# searched again with the real sear. Also carries 72de9ea (clsat_bp +1 per interval), so trace/status.tsv column 10
# is expected to differ in present rows only.
# Compared with the final run run_gb_v2_s22: threshold.tsv, copies.tsv, positions.tsv, trace/status.tsv.
# Usage: sbatch t17_nfix_rerun.sh <test_commit>
set -euo pipefail
trap 'echo "ERR line $LINENO" >&2' ERR
FIX=$1
B=/scratch/sk4386/satpipe_final; T=$B/stage22_test; cd "$T" || exit 1
REPO=$T/repo_$FIX; OLDS=$T/run_gb_v2_s22; SRC=$T/run_gb_v2_s22b; NEW=$T/run_gb_v2_s22n
export PATH=$REPO/bin:/scratch/sk4386/envs/satwf/bin:/home/sk4386/.conda/envs/bioinfo/bin:/scratch/sk4386/envs/molly/bin:$PATH
export TMPDIR=$T/tmp LC_ALL=C; mkdir -p "$TMPDIR"
test -d "$REPO" || git clone -q https://github.com/Toki-bio/CLsat_workflow.git "$REPO"
(cd "$REPO" && git fetch -q origin && git checkout -q "$FIX")
echo "code: $(cd "$REPO" && git log --oneline -1)"
test ! -e "$NEW" || { echo "FATAL: $NEW exists"; exit 1; }
(cd "$OLDS/outside" && find . -type f ! -path './blastdb/*' -print0 | sort -z | xargs -0 md5sum) > t17_old_md5.before
# copy: hard links for read-only inputs; real copies of everything the stage writes into
cp -al "$SRC" "$NEW"
cp --remove-destination "$SRC/manifest.json" "$NEW/manifest.json"
rm -rf "$NEW/logs" "$NEW/outside" "$NEW/tables" "$NEW/viewer_flankscan"
cp -a "$SRC/logs" "$NEW/logs"; cp -a "$SRC/tables" "$NEW/tables"; cp -a "$SRC/viewer_flankscan" "$NEW/viewer_flankscan"
mkdir -p "$NEW/outside"; cp -a "$SRC/outside/search" "$NEW/outside/search"; cp -al "$SRC/outside/blastdb" "$NEW/outside/blastdb"
echo "keys carried over: $(ls "$NEW"/outside/search/*.key | wc -l)"
CFG=$REPO/configs/gbv2_s22n.yaml
gawk -v N="$NEW" '/^run_name:/ { print "run_name: darevskia_gb_v2_s22n"; next } /^out_dir:/ { print "out_dir: " N; next } { print }' \
    "$T/repo_7c4c386/configs/gbv2_s22.yaml" > "$CFG"   # the final run's config (not in the repo)
cd "$REPO" || exit 1
satpipe check "$CFG" | tail -2
satpipe run "$CFG" --only 22_outside --force
cd "$T" || exit 1
(cd "$OLDS/outside" && find . -type f ! -path './blastdb/*' -print0 | sort -z | xargs -0 md5sum) > t17_old_md5.after
cmp t17_old_md5.before t17_old_md5.after && echo "run_gb_v2_s22 untouched"
echo "searches redone: $(find "$NEW/outside/search" -name '*.bed' -newer "$NEW/manifest.json" | wc -l)"
echo "== threshold old / new"; cat "$OLDS/outside/threshold.tsv"; echo; cat "$NEW/outside/threshold.tsv"
for f in copies.tsv copy_ids.tsv positions.tsv; do cmp -s "$OLDS/outside/$f" "$NEW/outside/$f" && echo "$f identical" || { echo "$f DIFFERS"; diff "$OLDS/outside/$f" "$NEW/outside/$f" | head -20 || true; }; done
gawk -F'\t' -v OFS='\t' '{ $10 = "x"; print }' "$OLDS/outside/trace/status.tsv" > t17_st_old; gawk -F'\t' -v OFS='\t' '{ $10 = "x"; print }' "$NEW/outside/trace/status.tsv" > t17_st_new
cmp -s t17_st_old t17_st_new && echo "trace/status.tsv identical apart from clsat_bp" || { echo "trace/status.tsv DIFFERS beyond clsat_bp"; diff t17_st_old t17_st_new | head || true; }
gawk -F'\t' 'FNR == NR { o[$1, $5] = $10; next } FNR > 1 && $8 == "present" { n++; d[$10 - o[$1, $5]]++ } END { for (k in d) print "clsat_bp new - old = " k ": " d[k] " of " n " present rows" }' \
    "$OLDS/outside/trace/status.tsv" "$NEW/outside/trace/status.tsv"
echo T17_DONE
