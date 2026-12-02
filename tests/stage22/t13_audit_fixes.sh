#!/bin/bash
#SBATCH -J s22_fix -c 32 --mem=64G -t 12:00:00 -o /scratch/sk4386/satpipe_final/stage22_test/t13.%j.out
# Stage 22 audit fixes (2026-12-03): the fixed code must give the final run's stage-22 outputs byte for byte.
#  A. 22_outside rerun with the fixed code on a copy of run_gb_v2_s22; search hits reused (key files written for them
#     by the key rule of outside_search.sh; `sear` replaced by a failing stub, so a key mismatch stops the run instead
#     of searching again); every file under outside/ compared with run_gb_v2_s22/outside.
#  B. viewer of the rerun (fixed code) vs viewer of run_gb_v2_s22 (code of the final run, 7c4c386).
#  C. viewer without stage-22 output (fixed code) vs run_gb_v2/viewer: only index.html may differ.
# Usage: sbatch t13_audit_fixes.sh <fixed_commit>
set -euo pipefail
trap 'echo "ERR line $LINENO" >&2' ERR
FIX=$1
B=/scratch/sk4386/satpipe_final; T=$B/stage22_test; cd "$T" || exit 1
OLDREPO=$T/repo_7c4c386; REPO=$T/repo_$FIX; OLDS=$T/run_gb_v2_s22; NEW=$T/run_gb_v2_s22b
export PATH=$REPO/bin:/scratch/sk4386/envs/satwf/bin:/home/sk4386/.conda/envs/bioinfo/bin:/scratch/sk4386/envs/molly/bin:$PATH
export TMPDIR=$T/tmp LC_ALL=C; mkdir -p "$TMPDIR"
test -d "$REPO" || git clone -q https://github.com/Toki-bio/CLsat_workflow.git "$REPO"
(cd "$REPO" && git fetch -q origin && git checkout -q "$FIX")
test ! -e "$NEW" || { echo "FATAL: $NEW exists"; exit 1; }
# guard on the final run's stage-22 outputs
(cd "$OLDS/outside" && find . -type f ! -path './blastdb/*' -print0 | sort -z | xargs -0 md5sum) > t13_old_md5.before
# A. copy: hard links for everything outside/ (read only), real files for what the stage writes
cp -al "$OLDS" "$NEW"
cp --remove-destination "$OLDS/manifest.json" "$NEW/manifest.json"
rm -rf "$NEW/logs" "$NEW/outside" "$NEW/viewer_flankscan"; cp -a "$OLDS/logs" "$NEW/logs"; cp -a "$OLDS/viewer_flankscan" "$NEW/viewer_flankscan"
mkdir -p "$NEW/outside"; cp -a "$OLDS/outside/search" "$NEW/outside/search"; cp -al "$OLDS/outside/blastdb" "$NEW/outside/blastdb"
# key files for the reused hits: same rule as outside_search.sh (queries made by the fixed outside_queries.sh)
QT=$TMPDIR/t13_q; rm -rf "$QT"
SHUFFLES=5 SEED=20261111 bash "$REPO/satpipe/stages/08_outside/outside_queries.sh" "$NEW/tables/families.tsv" "$QT" > /dev/null
SA="0.25 65 0"
while IFS=$'\t' read -r code g; do
    [[ -n "$code" && "${code:0:1}" != "#" ]] || continue
    G=$(printf '%s/%s\n' "$(cd "$(dirname "$g")" && pwd -P)" "$(basename "$g")")
    gkey=$(stat -L -c '%n %s %Y' "$G")
    gawk -F'\t' -v OFS='\t' -v c="$code" 'FNR==NR { ok[$1] = 1; next } $5 == c && ($2 in ok) { print $2, $3, $4, $1 }' \
        "$G.fai" "$NEW/regions/locus_master.tsv" | sort -k1,1 -k2,2n > "$TMPDIR/t13_loci.bed"
    cmp -s "$TMPDIR/t13_loci.bed" "$NEW/outside/search/$code.loci.bed" || { echo "FATAL: loci.bed of $code differs from the run's"; exit 1; }
    for qf in "$QT"/*x2.fa; do
        q=$(basename "$qf" .fa)
        test -f "$NEW/outside/search/$code.$q.bed" || { echo "FATAL: no hits $code.$q"; exit 1; }
        printf '%s\n' "$(cat "$qf" "$TMPDIR/t13_loci.bed" | md5sum | cut -d' ' -f1) $SA $gkey" > "$NEW/outside/search/$code.$q.key"
    done
done < "$NEW/tables/genomes.tsv"
echo "keys written: $(ls "$NEW"/outside/search/*.key | wc -l)"
mkdir -p "$T/t13_stub"; printf '#!/bin/bash\necho "sear stub called: a resume key did not match" >&2; exit 1\n' > "$T/t13_stub/sear"; chmod +x "$T/t13_stub/sear"
CFG=$REPO/configs/gbv2_s22b.yaml
gawk -v N="$NEW" -v S="$T/t13_stub/sear" '/^run_name:/ { print "run_name: darevskia_gb_v2_s22b"; next }
     /^out_dir:/ { print "out_dir: " N; next } /^  sear:/ { print "  sear: " S; next } { print }' \
    "$OLDREPO/configs/gbv2_s22.yaml" > "$CFG"
cd "$REPO" || exit 1
satpipe check "$CFG"
satpipe run "$CFG" --only 22_outside --force
cd "$T" || exit 1
(cd "$OLDS/outside" && find . -type f ! -path './blastdb/*' -print0 | sort -z | xargs -0 md5sum) > t13_old_md5.after
cmp t13_old_md5.before t13_old_md5.after && echo "run_gb_v2_s22 untouched"
n=0; d=0
for f in $(cd "$OLDS/outside" && find . -type f ! -path './blastdb/*' ! -name old_to_new_ids.tsv | sort); do
    n=$((n+1)); cmp -s "$OLDS/outside/$f" "$NEW/outside/$f" || { d=$((d+1)); echo "A DIFFER $f"; }
done
echo "A. outside files: $n, differ: $d"
(cd "$NEW/outside" && find . -type f ! -path './blastdb/*' ! -name '*.key' | sort) > t13_new.list
(cd "$OLDS/outside" && find . -type f ! -path './blastdb/*' ! -name old_to_new_ids.tsv | sort) > t13_old.list
echo "A. files only in one: $(comm -3 t13_old.list t13_new.list | wc -l)"; comm -3 t13_old.list t13_new.list | head
# B. viewers with stage 22 (the viewer writes logs/ and viewer_flankscan/ in the run folder: never into hard links)
OLDV=$T/run_gb_v2_s22v; test ! -e "$OLDV" || { echo "FATAL: $OLDV exists"; exit 1; }
cp -al "$OLDS" "$OLDV"; cp --remove-destination "$OLDS/manifest.json" "$OLDV/manifest.json"
rm -rf "$OLDV/logs" "$OLDV/viewer" "$OLDV/viewer_flankscan"; cp -a "$OLDS/logs" "$OLDV/logs"; cp -a "$OLDS/viewer_flankscan" "$OLDV/viewer_flankscan"
rm -rf "$T/t13_viewer_old" "$T/t13_viewer_new"
PATH=$OLDREPO/bin:$PATH satpipe viewer "$OLDV" --out "$T/t13_viewer_old"
satpipe viewer "$NEW" --out "$T/t13_viewer_new"
n=0; d=0
for f in $(cd "$T/t13_viewer_old" && find . -type f | sort); do n=$((n+1)); cmp -s "$T/t13_viewer_old/$f" "$T/t13_viewer_new/$f" || { d=$((d+1)); echo "B DIFFER $f"; }; done
echo "B. viewer files: $n, differ: $d; only in one: $(comm -3 <(cd "$T/t13_viewer_old" && find . -type f | sort) <(cd "$T/t13_viewer_new" && find . -type f | sort) | wc -l)"
# C. viewer without stage-22 output (run_gb_v2_view0 = hard-linked run_gb_v2 of t11)
rm -rf "$T/t13_viewer0"
satpipe viewer "$T/run_gb_v2_view0" --out "$T/t13_viewer0"
n=0; d=0
for f in $(cd "$B/run_gb_v2/viewer" && find . -type f | sort); do n=$((n+1)); cmp -s "$B/run_gb_v2/viewer/$f" "$T/t13_viewer0/$f" || { d=$((d+1)); echo "C DIFFER $f"; }; done
echo "C. viewer files: $n, differ: $d; only in one: $(comm -3 <(cd "$B/run_gb_v2/viewer" && find . -type f | sort) <(cd "$T/t13_viewer0" && find . -type f | sort) | wc -l)"
(cd "$B/run_gb_v2" && find . -type f ! -path './logs/*' -print0 | sort -z | xargs -0 md5sum) > t13_gbv2.md5
cmp <(LC_ALL=C sort -k2 old_md5.before) <(LC_ALL=C sort -k2 t13_gbv2.md5) && echo "run_gb_v2 untouched"   # old_md5.before was sorted in another locale
echo T13_DONE
