#!/bin/bash
#SBATCH -J t18_trace -c 32 --mem=64G -t 04:00:00 -o /scratch/sk4386/satpipe_final/stage22_test/t18.%j.out
# t18: outside_trace.sh run JOBS copies at a time (owner 2026-12-04 "yes" to speeding up the trace; "test thoroughly ...
# using ground truth controls"). Checks:
#  A. ground truth: toy assemblies with known answers (10 real molly copies between random 20-kb flanks; 8 target
#     assemblies, one scenario each) -> every status row checked against the expected status, coordinates, strand;
#     old serial code (OLD) and new code at JOBS=1 and JOBS=8 must give byte-identical outputs.
#  B. Darevskia regression: new code, JOBS=16, on the final Darevskia trace input -> status, regions, flanks_used
#     byte-identical to the trace of run_gb_v2_s22n (t17); aln files only counted: t17 made them with mafft --thread 8,
#     which is not reproducible (t18b); byte-exact alignments are checked by t18d (MAFFT_THREADS 1).
#  C. molly subset: first 150 copies (the contig-start case is the toy edge target), new code JOBS=16 -> rows and
#     alignments identical to those the running serial job (34590995, code 3f5089d) wrote for the same copies.
#  D. failure: a copy whose family query file is missing must make the script exit non-zero.
# Usage: sbatch t18_trace_parallel.sh <new_trace.sh> <old_trace.sh>
set -euo pipefail
trap 'echo "ERR line $LINENO" >&2' ERR
NEW=$1; OLD=$2
B=/scratch/sk4386/satpipe_final; T=$B/stage22_test/t18; cd "$B/stage22_test" || exit 1
export PATH=/scratch/sk4386/envs/satwf/bin:/home/sk4386/.conda/envs/bioinfo/bin:$PATH LC_ALL=C
export TMPDIR=$B/stage22_test/tmp; mkdir -p "$TMPDIR"
rm -rf -- "$T"; mkdir -p "$T/toy"; cd "$T" || exit 1
M=/scratch/sk4386/molly_final/run_loci_s22; MO=$M/outside
PASS=0; FAIL=0
ok()  { echo "PASS $*"; PASS=$((PASS+1)); }
bad() { echo "FAIL $*"; FAIL=$((FAIL+1)); }
same_dir() {   # $1 $2 trace dirs; byte compare of the three tables and every aln/*.aln.fa and aln/*.in.fa
    local d1=$1 d2=$2 f n=0 diff=0
    for f in status.tsv regions.tsv flanks_used.tsv; do cmp -s "$d1/$f" "$d2/$f" || { echo "  differs: $f"; diff=1; }; done
    for f in $(cd "$d1/aln" && ls); do n=$((n+1)); cmp -s "$d1/aln/$f" "$d2/aln/$f" || { echo "  differs: aln/$f"; diff=1; }; done
    [ "$(ls "$d1/aln" | wc -l)" = "$(ls "$d2/aln" | wc -l)" ] || { echo "  aln file counts differ"; diff=1; }
    echo "  compared 3 tables + $n aln files"; return $diff
}

# ---------------------------------------------------------------- A. ground truth toy
# 10 copies of 10 molly families (identity >= 85 %, 150-3,000 bp), sequences from the molly assemblies
gawk -F'\t' 'NR > 1 && $15 >= 85 && $7 >= 150 && $7 <= 3000 && !($14 in f) { f[$14] = 1; print $1, $3, $4, $5 + 1, $6, $14, $13; if (++n == 10) exit }' OFS='\t' \
    "$MO/copies.tsv" > toy/picked.tsv
[ "$(wc -l < toy/picked.tsv)" = 10 ] || { echo "FATAL: fewer than 10 copies picked"; exit 1; }
gawk -F'\t' 'FNR == NR { g[$1] = $2; next } { print $0 "\t" g[$2] }' "$M/tables/genomes.tsv" toy/picked.tsv > toy/picked_g.tsv
i=0; : > toy/copies.fa
while IFS=$'\t' read -r id code c s e fam sub g; do
    i=$((i+1)); n=$(printf '%02d' $i)
    printf '>%s\t%s\t%s\t%s\n' "L$n" "$fam" "$sub" "$id" >> toy/copies.fa
    samtools faidx "$g" "$c:$s-$e" | gawk '!/^>/ { printf "%s", toupper($0) } END { print "" }' >> toy/copies.fa
done < toy/picked_g.tsv
# assemblies and the expected table (gawk; random flanks: srand seed fixed)
gawk -v D=toy 'function rnd(n,   s, k) { s = ""; for (k = 0; k < n; k++) s = s substr("ACGT", int(rand() * 4) + 1, 1); return s }
  function rc(x,   y, k, b) { y = ""; for (k = length(x); k >= 1; k--) { b = substr(x, k, 1); y = y (b == "A" ? "T" : b == "C" ? "G" : b == "G" ? "C" : "A") }; return y }
  function fa(f, name, seq) { printf ">%s\n%s\n", name, seq > (D "/" f ".fa") }
  BEGIN { srand(20261204); FL = 20000 }
  /^>/ { split(substr($0, 2), h, "\t"); id = h[1]; fam[id] = h[2]; sub_[id] = h[3]; next }
  { cp[id] = $0; ids[++n] = id }
  END {
    for (i = 1; i <= n; i++) { id = ids[i]; L = length(cp[id]); lf = rnd(FL); rf = rnd(FL); S = lf cp[id] rf; T = length(S)
      fa("src", "S" id, S)
      fa("pres", "P" id, S)
      fa("minus", "M" id, rc(S))
      fa("empty", "E" id, lf rf)
      fa("other", "O" id, lf rnd(L) rf)
      fa("absent", "A" id, rnd(50000))
      fa("far", "F" id, lf rnd(60000) rf)
      fa("bigins", "B" id, lf cp[id] rnd(30000) rf)
      if (i == 1) { fa("src", "Dup", substr(rf, 1, 1000)); fa("edge", "G", substr(rf, 1001)) }
      else fa("edge", "N" id, rnd(30000))
      s = FL + 1; e = FL + L
      printf "%s\tsrc\tS%s\t%d\t%d\t%s\t%s\n", id, id, s, e, fam[id], sub_[id] > (D "/trace_in.tsv")
      # expected: id target status gap hL(contig:tin:strand) hR
      x = (D "/expected.tsv")
      printf "%s\tpres\tpresent\t%d\tP%s:%d:+\tP%s:%d:+\n", id, L, id, FL, id, FL + L + 1 > x
      printf "%s\tminus\tpresent\t%d\tM%s:%d:-\tM%s:%d:-\n", id, L, id, T - FL + 1, id, T - FL - L > x
      printf "%s\tempty\tempty\t0\tE%s:%d:+\tE%s:%d:+\n", id, id, FL, id, FL + 1 > x
      printf "%s\tother\tother_sequence\t%d\tO%s:%d:+\tO%s:%d:+\n", id, L, id, FL, id, FL + L + 1 > x
      printf "%s\tabsent\tnot_found\tNA\tnohit\tnohit\n", id > x
      printf "%s\tfar\tflanks_too_far\t%d\tF%s:%d:+\tF%s:%d:+\n", id, 60000, id, FL, id, FL + 60001 > x
      printf "%s\tbigins\tpresent\t%d\tB%s:%d:+\tB%s:%d:+\n", id, L + 30000, id, FL, id, FL + L + 30001 > x
      if (i == 1) printf "%s\tedge\tone_flank_only\tNA\tnohit\tG:-999:+\n", id > x
      else printf "%s\tedge\tnot_found\tNA\tnohit\tnohit\n", id > x
    } }' toy/copies.fa
for a in src pres minus empty other absent far bigins edge; do samtools faidx "toy/$a.fa"; printf '%s\t%s\n' "$a" "$T/toy/$a.fa"; done > toy/genomes.tsv
echo "toy: $(wc -l < toy/trace_in.tsv) copies x $(($(wc -l < toy/genomes.tsv) - 1)) targets; expected rows $(wc -l < toy/expected.tsv)"
run() {   # $1 script $2 jobs $3 out $4 trace_in $5 genomes $6 queries $7 db
    local t0=$SECONDS
    JOBS=$2 THREADS=8 bash "$1" "$4" "$5" "$6" "$7" "$3" 2> "$3.log"
    echo "  $(basename "$3"): $((SECONDS - t0)) s"
}
mkdir -p toy/db
run "$OLD" 1 "$T/A_old"   toy/trace_in.tsv toy/genomes.tsv "$MO/q" "$T/toy/db"
run "$NEW" 1 "$T/A_new1"  toy/trace_in.tsv toy/genomes.tsv "$MO/q" "$T/toy/db"
run "$NEW" 8 "$T/A_new8"  toy/trace_in.tsv toy/genomes.tsv "$MO/q" "$T/toy/db"
# ground truth check on each output
for d in A_old A_new1 A_new8; do
    gawk -F'\t' 'FNR == NR { E[$1, $2] = $3 "\t" $4 "\t" $5 "\t" $6; next }
        { split($6, l, ":"); split($7, r, ":")
          hl = ($6 ~ /:/) ? l[1] ":" l[2] ":" l[3] : $6; hr = ($7 ~ /:/) ? r[1] ":" r[2] ":" r[3] : $7
          got = $8 "\t" $9 "\t" hl "\t" hr; n++
          if (!(($1, $5) in E)) { print "  unexpected row " $1 " " $5; bad++; next }
          if (E[$1, $5] != got) { print "  " $1 " " $5 " expected [" E[$1, $5] "] got [" got "]"; bad++ }
          seen[$1, $5] = 1 }
        END { for (k in E) if (!(k in seen)) { split(k, x, SUBSEP); print "  missing row " x[1] " " x[2]; bad++ }
              print "  rows checked " n ", wrong " bad + 0; exit (bad > 0) }' toy/expected.tsv "$T/$d/status.tsv" \
      && ok "A ground truth $d" || bad "A ground truth $d"
done
gawk -F'\t' '$8 == "present" && $10 + 0 == 0 { print "  present without CLsat bp: " $1 " " $5; b = 1 } END { exit b }' "$T/A_old/status.tsv" \
    && ok "A present rows carry family bp" || bad "A present rows carry family bp"
gawk -F'\t' '$1 == "L01" && $2 == "edge" { f = 1 } END { exit f }' "$T/A_old/regions.tsv" && ok "A edge: no region row for the place before the contig start" || bad "A edge region row"
gawk '/^>/ { if (n > m) m = n; n = 0; next } { n += length($0) } END { if (n > m) m = n; exit !(m > 10000) }' "$T/A_old/aln/L01.in.fa" \
    && [ -s "$T/A_old/aln/L01.aln.fa" ] && ok "A bigins: >10-kb alignment made (mafft --auto)" || bad "A bigins alignment"
same_dir "$T/A_old" "$T/A_new1" && ok "A new JOBS=1 == old" || bad "A new JOBS=1 != old"
same_dir "$T/A_old" "$T/A_new8" && ok "A new JOBS=8 == old" || bad "A new JOBS=8 != old"

# ---------------------------------------------------------------- B. Darevskia regression
DV=$B/stage22_test/run_gb_v2_s22n
run "$NEW" 16 "$T/B_new16" "$DV/outside/trace_in.tsv" "$B/stage22_test/dar_genomes/genomes.tsv" "$DV/outside/q" "$DV/outside/blastdb"
d=0; for f in status.tsv regions.tsv flanks_used.tsv; do cmp -s "$DV/outside/trace/$f" "$T/B_new16/$f" || { echo "  differs: $f"; d=1; }; done
n=0; for f in $(cd "$DV/outside/trace/aln" && ls); do cmp -s "$DV/outside/trace/aln/$f" "$T/B_new16/aln/$f" || n=$((n+1)); done
echo "  aln files differing from t17 (mafft --thread 8 there): $n"
[ $d = 0 ] && ok "B Darevskia JOBS=16 tables == final trace" || bad "B Darevskia tables differ"

# ---------------------------------------------------------------- C. molly subset vs the running serial job
gawk -F'\t' 'NR <= 150' "$MO/trace_in.tsv" > C_in.tsv
run "$NEW" 16 "$T/C_new16" C_in.tsv "$M/tables/genomes.tsv" "$MO/q" "$MO/blastdb"
mkdir -p C_ref/aln
for f in status.tsv regions.tsv flanks_used.tsv; do gawk -F'\t' 'FNR == NR { k[$1] = 1; next } ($1 in k)' C_in.tsv "$MO/trace/$f" > "C_ref/$f"; done
gawk -F'\t' '{ print $1 }' C_in.tsv | while read -r id; do for x in aln.fa in.fa; do [ -f "$MO/trace/aln/$id.$x" ] && cp "$MO/trace/aln/$id.$x" C_ref/aln/; done; done
echo "  reference rows: $(wc -l < C_ref/status.tsv) (expected $(( $(wc -l < C_in.tsv) * 3 )))"
same_dir "$T/C_ref" "$T/C_new16" && ok "C molly subset JOBS=16 == serial job" || bad "C molly subset differs"
gawk -F'\t' '$1 == "SFmex00586" && $5 == "Flat" { print "  SFmex00586 Flat: " $8 " " $7 }' "$T/C_new16/status.tsv"

# ---------------------------------------------------------------- D. a failing copy stops the script
printf 'L99\tsrc\tSL01\t20001\t20100\tNOFAM\tNOFAM\n' > D_in.tsv
cat toy/trace_in.tsv >> D_in.tsv
if JOBS=4 THREADS=4 bash "$NEW" D_in.tsv toy/genomes.tsv "$MO/q" "$T/toy/db" "$T/D_new4" 2> D.log; then bad "D failing copy: exit 0"
else ok "D failing copy: exit $?"; fi

echo "== t18: $PASS passed, $FAIL failed"
echo T18_DONE
