#!/bin/bash
#SBATCH -J t20_trace -c 16 --mem=32G -t 01:00:00 -o /scratch/sk4386/satpipe_final/stage22_test/t20.%j.out
# t20: trace "empty" only when both flank windows touch the copy; place_uncertain when a window is farther out
# (owner 2026-12-04 "yes fix the trace and rerun"). Ground truth toy, 10 real molly copies of 150-400 bp between random
# 20-kb flanks:
#   copies 1-5: the 1,000 bp next to the copy on each side are duplicated on another source contig, so the nearest
#               single-copy windows are 1,000 bp out (dL = dR = 1000);  copies 6-10: windows touch the copy (0, 0).
#   targets: pres  = source sequence                                   -> present (all)
#            empty = flanks without the copy                           -> 1-5 place_uncertain (gap 0), 6-10 empty (gap 0)
#            del   = copy present, L+30 bp deleted 1,000 bp left of it -> 1-5 place_uncertain (gap -30: the projection
#                    misses the copy, as molly SFmex01455 -> mex), 6-10 present (the deletion is outside their windows)
# Checks: new code right on every row; old code (argument 2) gives "empty" on the 10 rows of copies 1-5 (the bug the
# test must catch) and is otherwise identical to new; new JOBS=1 and JOBS=8 byte-identical.
# Usage: sbatch t20_trace_place_uncertain.sh <new_trace.sh> <old_trace.sh>
set -euo pipefail
trap 'echo "ERR line $LINENO" >&2' ERR
NEW=$1; OLD=$2
B=/scratch/sk4386/satpipe_final; T=$B/stage22_test/t20; cd "$B/stage22_test" || exit 1
export PATH=/scratch/sk4386/envs/satwf/bin:/home/sk4386/.conda/envs/bioinfo/bin:$PATH LC_ALL=C
export TMPDIR=$B/stage22_test/tmp; mkdir -p "$TMPDIR"
rm -rf -- "$T"; mkdir -p "$T/toy"; cd "$T" || exit 1
M=/scratch/sk4386/molly_final/run_loci_s22; MO=$M/outside
PASS=0; FAIL=0
ok()  { echo "PASS $*"; PASS=$((PASS+1)); }
bad() { echo "FAIL $*"; FAIL=$((FAIL+1)); }

gawk -F'\t' 'NR > 1 && $15 >= 85 && $7 >= 150 && $7 <= 400 && !($14 in f) { f[$14] = 1; print $1, $3, $4, $5 + 1, $6, $14, $13; if (++n == 10) exit }' OFS='\t' \
    "$MO/copies.tsv" > toy/picked.tsv
[ "$(wc -l < toy/picked.tsv)" = 10 ] || { echo "FATAL: fewer than 10 copies picked"; exit 1; }
gawk -F'\t' 'FNR == NR { g[$1] = $2; next } { print $0 "\t" g[$2] }' "$M/tables/genomes.tsv" toy/picked.tsv > toy/picked_g.tsv
i=0; : > toy/copies.fa
while IFS=$'\t' read -r id code c s e fam sub g; do
    i=$((i+1)); n=$(printf '%02d' $i)
    printf '>%s\t%s\t%s\t%s\n' "L$n" "$fam" "$sub" "$id" >> toy/copies.fa
    samtools faidx "$g" "$c:$s-$e" | gawk '!/^>/ { printf "%s", toupper($0) } END { print "" }' >> toy/copies.fa
done < toy/picked_g.tsv
gawk -v D=toy 'function rnd(n,   s, k) { s = ""; for (k = 0; k < n; k++) s = s substr("ACGT", int(rand() * 4) + 1, 1); return s }
  function fa(f, name, seq) { printf ">%s\n%s\n", name, seq > (D "/" f ".fa") }
  BEGIN { srand(20261205); FL = 20000; W = 1000 }
  /^>/ { split(substr($0, 2), h, "\t"); id = h[1]; fam[id] = h[2]; sub_[id] = h[3]; next }
  { cp[id] = $0; ids[++n] = id }
  END {
    for (i = 1; i <= n; i++) { id = ids[i]; L = length(cp[id]); lf = rnd(FL); rf = rnd(FL); X = L + 30
      fa("src", "S" id, lf cp[id] rf)
      if (i <= 5) fa("src", "R" id, rnd(3000) substr(lf, FL - W + 1) rnd(3000) substr(rf, 1, W) rnd(3000))
      fa("pres", "P" id, lf cp[id] rf)
      fa("empty", "E" id, lf rf)
      fa("del", "D" id, substr(lf, 1, FL - W) substr(lf, FL - W + X + 1) cp[id] rf)
      printf "%s\tsrc\tS%s\t%d\t%d\t%s\t%s\n", id, id, FL + 1, FL + L, fam[id], sub_[id] > (D "/trace_in.tsv")
      x = (D "/expected.tsv"); far = (i <= 5)
      printf "%s\tpres\tpresent\t%d\t%d\n", id, L, far ? W : 0 > x
      printf "%s\tempty\t%s\t0\t%d\n", id, far ? "place_uncertain" : "empty", far ? W : 0 > x
      printf "%s\tdel\t%s\t%d\t%d\n", id, far ? "place_uncertain" : "present", far ? -30 : L, far ? W : 0 > x
    } }' toy/copies.fa
for a in src pres empty del; do samtools faidx "toy/$a.fa"; printf '%s\t%s\n' "$a" "$T/toy/$a.fa"; done > toy/genomes.tsv
echo "toy: $(wc -l < toy/trace_in.tsv) copies; expected rows $(wc -l < toy/expected.tsv)"
mkdir -p toy/db
for v in old:$OLD:1 new1:$NEW:1 new8:$NEW:8; do IFS=: read -r name sc j <<< "$v"
    t0=$SECONDS; JOBS=$j THREADS=8 bash "$sc" toy/trace_in.tsv toy/genomes.tsv "$MO/q" "$T/toy/db" "$T/$name" 2> "$T/$name.log"
    echo "  $name: $((SECONDS - t0)) s"; done
# window distances as designed
gawk -F'\t' '{ split($2, a, "="); split($3, b, "="); n = substr($1, 2) + 0; w = (n <= 5) ? 1000 : 0
    if (a[2] != w || b[2] != w) { print "  " $1 " windows " a[2] "/" b[2] ", designed " w; e = 1 } } END { exit e }' new1/flanks_used.tsv \
    && ok "windows at the designed distance (1-5: 1000, 6-10: 0)" || bad "window distances"
# new code: every row as expected (status, gap)
chk() { gawk -F'\t' 'FNR == NR { E[$1, $2] = $3 "\t" $4; next }
    { got = $8 "\t" $9; n++; if (E[$1, $5] != got) { print "  " $1 " " $5 " expected [" E[$1, $5] "] got [" got "]"; b++ } }
    END { print "  rows checked " n ", wrong " b + 0; exit (b > 0 || n != 30) }' toy/expected.tsv "$1/status.tsv"; }
chk new1 && ok "new: ground truth" || bad "new: ground truth"
# old code: the 10 rows of copies 1-5 in empty/del must be "empty" (the bug), all other rows as new
gawk -F'\t' 'FNR == NR { o[$1, $5] = $8 "\t" $9; next }
    { k = $1 SUBSEP $5; n++
      if ($8 == "place_uncertain") { split(o[k], x, "\t"); if (x[1] == "empty" && x[2] == $9) bug++; else { print "  old " $1 " " $5 ": " o[k]; b++ } }
      else if (o[k] != $8 "\t" $9) { print "  old differs " $1 " " $5; b++ } }
    END { print "  old rows with the bug: " bug + 0; exit (b > 0 || bug != 10) }' old/status.tsv new1/status.tsv \
    && ok "old code shows the bug on exactly the 10 designed rows" || bad "old vs new"
d=0; for f in status.tsv regions.tsv flanks_used.tsv; do cmp -s new1/$f new8/$f || { echo "  differs: $f"; d=1; }; done
for f in $(cd new1/aln && ls); do cmp -s new1/aln/$f new8/aln/$f || { echo "  differs: aln/$f"; d=1; }; done
[ $d = 0 ] && ok "new JOBS=1 == JOBS=8" || bad "JOBS=1 vs 8"
echo "== t20: $PASS passed, $FAIL failed"
echo T20_DONE
