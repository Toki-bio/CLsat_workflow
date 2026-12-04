#!/bin/bash
#SBATCH -J t18b -c 32 --mem=64G -t 02:00:00 -o /scratch/sk4386/satpipe_final/stage22_test/t18b.%j.out
# t18b: t18 part B failed on 3 of 159 alignment files (tables identical) against the trace t17 wrote on 2026-12-03 on
# another node; the same mafft on the identical input files gives one stable result today (6 repeats, --thread 8 and 1).
# Here old serial code and new parallel code run in ONE job on the Darevskia trace input: old twice, new JOBS=16 once.
# Result (job 34593499, cn16, 2026-12-04): old1 == old2; new16 differed in 2 aln files, one equal to t17 -> mafft --thread 8
# is not reproducible; fixed by MAFFT_THREADS [1], see t18d. To rerun: the unv/unn genome files were deleted in the
# darcactus clean-up; use the genome table t18d writes (stage22_test/dar_genomes/genomes.tsv).
# Usage: sbatch t18b_trace_same_job.sh <new_trace.sh> <old_trace.sh>
set -euo pipefail
trap 'echo "ERR line $LINENO" >&2' ERR
NEW=$1; OLD=$2
B=/scratch/sk4386/satpipe_final; T=$B/stage22_test/t18b; DV=$B/stage22_test/run_gb_v2_s22n
export PATH=/scratch/sk4386/envs/satwf/bin:/home/sk4386/.conda/envs/bioinfo/bin:$PATH LC_ALL=C
export TMPDIR=$B/stage22_test/tmp; mkdir -p "$TMPDIR"
rm -rf -- "$T"; mkdir -p "$T"; cd "$T" || exit 1
echo "node $(hostname)"
for v in old1 old2 new16; do
    t0=$SECONDS; s=$OLD; j=1; [ "$v" = new16 ] && { s=$NEW; j=16; }
    JOBS=$j THREADS=8 bash "$s" "$DV/outside/trace_in.tsv" "$DV/tables/genomes.tsv" "$DV/outside/q" "$DV/outside/blastdb" "$T/$v" 2> "$T/$v.log"
    echo "$v: $((SECONDS - t0)) s"
done
for v in old2 new16; do
    d=0; for f in status.tsv regions.tsv flanks_used.tsv; do cmp -s "old1/$f" "$v/$f" || { echo "  $v differs: $f"; d=1; }; done
    n=0; for f in $(cd old1/aln && ls); do n=$((n+1)); cmp -s "old1/aln/$f" "$v/aln/$f" || { echo "  $v differs: aln/$f"; d=1; }; done
    [ "$(ls old1/aln | wc -l)" = "$(ls "$v/aln" | wc -l)" ] || { echo "  $v: aln file count differs"; d=1; }
    [ $d = 0 ] && echo "PASS $v == old1 (3 tables + $n aln files)" || echo "FAIL $v != old1"
done
for i in Sarmf00010 Sarmm00017 Smix00003; do
    echo "$i  t17 $(md5sum < "$DV/outside/trace/aln/$i.aln.fa" | cut -c1-8)  old1 $(md5sum < "old1/aln/$i.aln.fa" | cut -c1-8)  new16 $(md5sum < "new16/aln/$i.aln.fa" | cut -c1-8)"
done
echo T18B_DONE
