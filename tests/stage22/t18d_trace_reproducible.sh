#!/bin/bash
#SBATCH -J t18d -c 32 --mem=64G -t 02:00:00 -o /scratch/sk4386/satpipe_final/stage22_test/t18d.%j.out
# t18d: t18b showed mafft --thread 8 gives different alignments for the same input from run to run (old serial code:
# 2 runs equal; new JOBS=16 run differed in 2 of 159 files, one of them equal to the t17 file). outside_trace.sh now runs
# mafft with MAFFT_THREADS [1]. Check on the Darevskia trace input:
#  1. serial (JOBS=1) once, then two JOBS=16 runs AT THE SAME TIME (the heaviest load) -> all three byte-identical,
#     every aln file included;
#  2. status/regions/flanks_used of all three == the stored t17 trace (run_gb_v2_s22n), which they must not change.
# Usage: sbatch t18d_trace_reproducible.sh <trace.sh>
set -euo pipefail
trap 'echo "ERR line $LINENO" >&2' ERR
S=$1
B=/scratch/sk4386/satpipe_final; T=$B/stage22_test/t18d; DV=$B/stage22_test/run_gb_v2_s22n
export PATH=/scratch/sk4386/envs/satwf/bin:/home/sk4386/.conda/envs/bioinfo/bin:$PATH LC_ALL=C
export TMPDIR=$B/stage22_test/tmp; mkdir -p "$TMPDIR"
rm -rf -- "$T"; mkdir -p "$T"; cd "$T" || exit 1
echo "node $(hostname)"
# the unpacked unm/unp the Darevskia runs used were deleted in the owner-approved darcactus clean-up of 2026-12-04;
# unpack them again from the kept NCBI .gz with the command of darcactus/code/download_assemblies.sbatch into the
# test folder, check sequence count and bp against darcactus/genomes/genomes.summary.txt, use a test genome table
G=$B/stage22_test/dar_genomes; mkdir -p "$G"; R=/scratch/sk4386/darcactus/genomes/raw
for p in "unm GCA_032766585.1_D.uni.mHiFi.1.0" "unp GCA_032766555.1_D.uni.pHiFi.1.0"; do
    set -- $p
    [ -s "$G/$1.fa.fai" ] || { zcat "$R/$2_genomic.fna.gz" | gawk '/^>/{print $1; next} {print}' > "$G/$1.fa"; samtools faidx "$G/$1.fa"; }
    got="$(wc -l < "$G/$1.fa.fai") $(gawk '{s+=$2} END{print s}' "$G/$1.fa.fai")"
    want=$(gawk -v c="$1" '$1 == c {print $2, $4}' /scratch/sk4386/darcactus/genomes/genomes.summary.txt)
    [ "$got" = "$want" ] && echo "  $1 unpacked: $got (sequences bp) = summary" || { echo "FATAL $1: $got != summary $want"; exit 1; }
done
gawk -F'	' -v G="$G" 'BEGIN{OFS="	"} $1 == "unv" {$2 = G "/unm.fa"} $1 == "unn" {$2 = G "/unp.fa"} {print}' "$DV/tables/genomes.tsv" > "$G/genomes.tsv"
cat "$G/genomes.tsv"
run() { JOBS=$2 THREADS=8 bash "$S" "$DV/outside/trace_in.tsv" "$G/genomes.tsv" "$DV/outside/q" "$DV/outside/blastdb" "$T/$1" 2> "$T/$1.log"; }
t0=$SECONDS; run s1 1; echo "s1 (JOBS=1): $((SECONDS - t0)) s"
t0=$SECONDS; run p1 16 & a=$!; run p2 16 & b=$!; wait $a; wait $b; echo "p1+p2 (JOBS=16, together): $((SECONDS - t0)) s"
P=0; F=0
for v in p1 p2; do
    d=0; for f in status.tsv regions.tsv flanks_used.tsv; do cmp -s "s1/$f" "$v/$f" || { echo "  $v differs: $f"; d=1; }; done
    n=0; for f in $(cd s1/aln && ls); do n=$((n+1)); cmp -s "s1/aln/$f" "$v/aln/$f" || { echo "  $v differs: aln/$f"; d=1; }; done
    [ "$(ls s1/aln | wc -l)" = "$(ls "$v/aln" | wc -l)" ] || { echo "  $v: aln file count differs"; d=1; }
    [ $d = 0 ] && { echo "PASS $v == s1 (3 tables + $n aln files)"; P=$((P+1)); } || { echo "FAIL $v != s1"; F=$((F+1)); }
done
d=0; for f in status.tsv regions.tsv flanks_used.tsv; do cmp -s "$DV/outside/trace/$f" "s1/$f" || { echo "  differs from t17: $f"; d=1; }; done
[ $d = 0 ] && { echo "PASS tables == t17"; P=$((P+1)); } || { echo "FAIL tables != t17"; F=$((F+1)); }
n=0; for f in $(cd s1/aln && ls); do cmp -s "$DV/outside/trace/aln/$f" "s1/aln/$f" || n=$((n+1)); done
echo "  aln files differing from t17 (made with mafft --thread 8): $n"
echo "== t18d: $P passed, $F failed"
echo T18D_DONE
