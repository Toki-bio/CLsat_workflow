#!/bin/bash
# Stage 22 GLM verify-pass fixes (2026-12-03), output-neutral checks on the final run's inputs:
#  A. outside_queries.sh of the fixed commit vs the final run's outside/q (byte for byte)
#  B. families.tsv whose last line has no newline: the last family's query is written (old code skipped it)
#  C. families.tsv without data rows: exit 1 with a message (old code: ls error)
#  D. outside_views.py of the fixed commit on the rerun's inputs vs the final run's views/ (byte for byte)
# Usage: bash t16_glm_verify_fixes.sh <fixed_commit>      (Monsoon login node is enough: no search, a few minutes)
set -euo pipefail
trap 'echo "ERR line $LINENO" >&2' ERR
FIX=$1
B=/scratch/sk4386/satpipe_final; T=$B/stage22_test; cd "$T" || exit 1
REPO=$T/repo_$FIX; OLDS=$T/run_gb_v2_s22; NEW=$T/run_gb_v2_s22b
export PATH=/scratch/sk4386/envs/satwf/bin:/home/sk4386/.conda/envs/bioinfo/bin:$PATH LC_ALL=C
test -d "$REPO" || git clone -q https://github.com/Toki-bio/CLsat_workflow.git "$REPO"
(cd "$REPO" && git fetch -q origin && git checkout -q "$FIX")
Q=$REPO/satpipe/stages/08_outside/outside_queries.sh
W=$T/t16; rm -rf "$W"; mkdir -p "$W"
# A
SHUFFLES=5 SEED=20261111 bash "$Q" "$OLDS/tables/families.tsv" "$W/q" > /dev/null
d=0; n=0
for f in $(cd "$OLDS/outside/q" && find . -type f | sort); do n=$((n+1)); cmp -s "$OLDS/outside/q/$f" "$W/q/$f" || { d=$((d+1)); echo "A DIFFER $f"; }; done
echo "A. query files: $n, differ: $d, only in one: $(comm -3 <(cd "$OLDS/outside/q" && find . -type f | sort) <(cd "$W/q" && find . -type f | sort) | wc -l)"
# B
gawk 'NR < 4' "$OLDS/tables/families.tsv" > "$W/fam_nonl.tsv"; gawk 'NR == 4' "$OLDS/tables/families.tsv" | tr -d '\n' >> "$W/fam_nonl.tsv"
SHUFFLES=1 bash "$Q" "$W/fam_nonl.tsv" "$W/qB" > /dev/null
last=$(gawk 'NR == 4 { print $1 }' "$OLDS/tables/families.tsv")
test -s "$W/qB/${last}x2.fa" && echo "B. last family without newline: ${last}x2.fa written" || { echo "B FAIL"; exit 1; }
# C
printf '# nothing\n' > "$W/fam_empty.tsv"
if SHUFFLES=1 bash "$Q" "$W/fam_empty.tsv" "$W/qC" 2> "$W/qC.err" > /dev/null; then echo "C FAIL: exit 0"; exit 1; fi
echo "C. no family rows: exit 1, message: $(cat "$W/qC.err")"
# D
O=$NEW/outside
python3 "$REPO/satpipe/stages/08_outside/outside_views.py" --copies "$O/copies.tsv" --positions "$O/positions.tsv" --trace "$O/trace" \
    --genomes "$NEW/tables/genomes.tsv" --subx "$NEW/anchored/subfamilies.anchored.fa" --families "$NEW/tables/families.tsv" \
    --out "$W/views" --flank-class "$O/ortho/flank_class.tsv" 2> "$W/views.err"
n=0; d=0
for f in $(cd "$OLDS/outside/views" && find . -type f | sort); do n=$((n+1)); cmp -s "$OLDS/outside/views/$f" "$W/views/$f" || { d=$((d+1)); echo "D DIFFER $f"; }; done
echo "D. views files: $n, differ: $d, only in one: $(comm -3 <(cd "$OLDS/outside/views" && find . -type f | sort) <(cd "$W/views" && find . -type f | sort) | wc -l)"
echo T16_DONE
