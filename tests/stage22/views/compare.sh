#!/usr/bin/env bash
# Byte comparison of a views folder made by outside_views.py with the published one-off files.
# Usage: compare.sh <views_dir> <published_solos_dir> <published_copy_checks.tsv>
# Per folder: files published, made, identical (cmp), different, missing on either side; list of the different files.
set -euo pipefail
V=$1; P=$2; CC=$3
cmpset() {   # label, published glob dir, pattern
  local lab=$1 dir=$2 pat=$3 n=0 same=0 diff=0 miss=0 extra=0 f b
  : > "$V/.diff_$lab.txt"
  for f in "$P/$dir"/$pat; do
    [ -e "$f" ] || continue; b=$(basename "$f"); n=$((n+1))
    if [ ! -e "$V/$dir/$b" ]; then miss=$((miss+1)); echo "missing $dir/$b" >> "$V/.diff_$lab.txt"
    elif cmp -s "$f" "$V/$dir/$b"; then same=$((same+1))
    else diff=$((diff+1)); echo "differs $dir/$b" >> "$V/.diff_$lab.txt"; fi
  done
  for f in "$V/$dir"/$pat; do
    [ -e "$f" ] || continue; b=$(basename "$f")
    [ -e "$P/$dir/$b" ] || { extra=$((extra+1)); echo "extra $dir/$b" >> "$V/.diff_$lab.txt"; }
  done
  printf '%-22s published %4d  identical %4d  different %4d  missing %4d  extra %4d\n' "$lab" $n $same $diff $miss $extra
}
cmpset aln_fa aln '*.fa'
cmpset aln_bed aln '*.bed'
cmpset flanks flanks '*.fa'
cmpset orth orth '*.fa'
cmpset traced_aln traced '*.aln.fa'
cmpset traced_bed traced '*.bed'
cmpset traced_tables traced '*.t[sx][vt]'
cmpset stacked stacked '*.stacked.fa'
cmpset boundaries boundaries '*.tsv'
if cmp -s "$CC" "$V/copy_checks.tsv"; then echo "copy_checks.tsv        identical"; else echo "copy_checks.tsv        DIFFERENT"; fi
