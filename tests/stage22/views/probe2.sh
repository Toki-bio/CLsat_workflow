#!/usr/bin/env bash
# Read-only: format of families.tsv and the anchored sub-subfamily consensuses against the one-off cons.fa.
set -euo pipefail
B=/scratch/sk4386/satpipe_final
cut -c1-80 $B/run_gb_v2/tables/families.tsv
grep '>' $B/run_gb_v2/anchored/subfamilies.anchored.fa | head -20
ls -la $B/run_gb_v2/tables/subx
norm() { gawk '/^>/ { n = substr($1, 2); next } { s[n] = s[n] toupper($0) } END { for (k in s) print k "\t" s[k] }' "$1" | sort; }
diff <(norm $B/run_gb_v2/anchored/subfamilies.anchored.fa | cut -c1-70) <(norm $B/solos/views/cons.fa | cut -c1-70) || true
for f in $B/run_gb_v2/tables/subx/*; do echo "== $f"; diff <(norm "$f" | cut -c1-70) <(norm $B/solos/views/cons.fa | cut -c1-70) > /dev/null && echo SAME_AS_CONS || echo differs; done
