#!/bin/bash
#SBATCH -J s22_repro -c 8 --mem=16G -t 2:00:00 -o /scratch/sk4386/satpipe_final/stage22_test/t14.%j.out
# Reproductions of the stage-22 audit findings (2026-12-03): each case runs the code of the final run (7c4c386) and the
# fixed code on the same toy input; the line "OLD ... / NEW ..." shows the failure and the fix.
# Usage: sbatch t14_audit_repro.sh <fixed_commit>
set -uo pipefail
FIX=$1
B=/scratch/sk4386/satpipe_final; T=$B/stage22_test; R=$T/run_gb_v2_s22
OLD=$T/repo_7c4c386/satpipe/stages/08_outside; NEWS=$T/repo_$FIX/satpipe/stages/08_outside
export PATH=/scratch/sk4386/envs/satwf/bin:/home/sk4386/.conda/envs/bioinfo/bin:$PATH TMPDIR=$T/tmp LC_ALL=C
D=$T/t14; rm -rf "$D"; mkdir -p "$D"; cd "$D" || exit 1
test -d "$NEWS" || { echo "FATAL: fixed repo missing (run t13 first)"; exit 1; }
# toy genome: 200 kb of the first unv contig
G=/scratch/sk4386/darcactus/genomes/unm.fa; c=$(head -1 "$G.fai" | cut -f1)
samtools faidx "$G" "$c:1-200000" | gawk 'NR == 1 { print ">chr"; next } 1' > g.fa; samtools faidx g.fa
printf 'toy\t%s/g.fa\n' "$D" > genomes.tsv

echo "== D1 search resume after the query changed (fake sear writes the query md5 as the hit name)"
mkdir -p fake q; : > loci.tsv
cat > fake/sear <<'EOF'
#!/bin/bash
q=$3; g=$4; printf 'chr\t1\t10\t%s\n' "$(md5sum < "$q" | cut -c1-8)" > "${g:0:3}-${q%.fa}.bed"
EOF
chmod +x fake/sear
for v in OLD NEW; do
    S=$OLD; [ $v = NEW ] && S=$NEWS
    rm -rf q s_$v; mkdir q; printf '>a\nACGTACGTAAAA\n' > q/CLsat1x2.fa
    SEAR=$D/fake/sear bash "$S/outside_search.sh" toy g.fa loci.tsv q s_$v > /dev/null 2>&1
    printf '>a\nTTTTGGGGCCCC\n' > q/CLsat1x2.fa; want=$(md5sum < q/CLsat1x2.fa | cut -c1-8)
    SEAR=$D/fake/sear bash "$S/outside_search.sh" toy g.fa loci.tsv q s_$v > s_$v.log 2>&1
    got=$(cut -f4 s_$v/toy.CLsat1x2.bed)
    [ "$got" = "$want" ] && echo "$v: hits made with the current query" || echo "$v: STALE hits of the earlier query reused ($(grep -c 'done before' s_$v.log) query skipped)"
done

echo "== D2 junction reads with an unreadable read file"
printf 'p1\ttoy\tchr\t100000\tjunction\n' > points.tsv; printf 'toy\t%s/missing.bam\n' "$D" > reads.tsv
for v in OLD NEW; do
    S=$OLD; [ $v = NEW ] && S=$NEWS
    THREADS=4 bash "$S/outside_junction_reads.sh" points.tsv genomes.tsv reads.tsv jr_$v > jr_$v.log 2>&1; rc=$?
    echo "$v: exit $rc; crossing rows: $(tail -n +2 jr_$v/crossing.tsv 2>/dev/null | tr '\n' ' ')"
done

echo "== D3 read check with an unreadable read file (repeat-word filter given, as in the KIT regression)"
mkdir -p tr/fl tr/aln qq; cp "$R/outside/q/CLsat1x2.fa" qq/
samtools faidx g.fa chr:99001-99400 | gawk 'NR == 1 { print ">x_L"; next } 1' > tr/fl/x.fa; samtools faidx g.fa chr:101001-101400 | gawk 'NR == 1 { print ">x_R"; next } 1' >> tr/fl/x.fa
printf 'x\tL_window_distance=0\tR_window_distance=0\tL_unique=1\tR_unique=1\n' > tr/flanks_used.tsv
printf 'x\ttoy\tchr\t99401\t101000\tCLsat1\tCLsat1.1\n' > tab.tsv; echo x > ids.txt; : > empty.txt
printf 'toy\t%s/missing.fa\n' "$D" > reads2.tsv
for v in OLD NEW; do
    S=$OLD; [ $v = NEW ] && S=$NEWS
    DROP=$D/empty.txt bash "$S/outside_readcheck.sh" ids.txt tab.tsv tr qq genomes.tsv reads2.tsv rc_$v > rc_$v.log 2>&1; rc=$?
    echo "$v: exit $rc; reads.tsv rows: $(( $(wc -l < rc_$v/reads.tsv 2>/dev/null || echo 1) - 1 ))"
done

echo "== D4 copies step: last TRF file of the list missing; then identity with the full list (unv, real hits, no controls)"
printf 'unv\t%s\n' "$G" > g_unv.tsv
gawk -F'\t' '$1 == "unv"' "$R/outside/trf_list.tsv" > trf_ok.tsv; { cat trf_ok.tsv; printf 'unv\t%s/missing.dat\n' "$D"; } > trf_bad.tsv
for v in OLD NEW; do
    S=$OLD; [ $v = NEW ] && S=$NEWS
    SHUFFLES=0 THREADS=8 bash "$S/outside_copies.sh" g_unv.tsv "$R/tables/families.tsv" "$R/tables/subx" "$R/outside/search" "$R/outside/q" trf_bad.tsv cp_bad_$v > cp_bad_$v.log 2>&1; rc=$?
    echo "$v (missing TRF file last): exit $rc; clusters: $(( $(wc -l < cp_bad_$v/clusters_all.tsv 2>/dev/null || echo 1) - 1 ))"
    SHUFFLES=0 THREADS=8 bash "$S/outside_copies.sh" g_unv.tsv "$R/tables/families.tsv" "$R/tables/subx" "$R/outside/search" "$R/outside/q" trf_ok.tsv cp_ok_$v > cp_ok_$v.log 2>&1
    echo "$v (full list): exit $?"
done
cmp -s cp_ok_OLD/clusters_all.tsv cp_ok_NEW/clusters_all.tsv && echo "full list: clusters_all IDENTICAL old vs new" || echo "full list: clusters_all DIFFER"
gawk -F'\t' 'NR==FNR { if (FNR > 1 && $2 == "real" && $3 == "unv") r[$1] = $0; next } FNR > 1 { n++; if (r[$1] == $0) s++ } END { print "unv real rows equal to the final run: " s + 0 " of " n + 0 }' \
    "$R/outside/copies/clusters_all.tsv" cp_ok_NEW/clusters_all.tsv
: > trf_none.tsv
SHUFFLES=0 THREADS=8 bash "$NEWS/outside_copies.sh" g_unv.tsv "$R/tables/families.tsv" "$R/tables/subx" "$R/outside/search" "$R/outside/q" trf_none.tsv cp_none > cp_none.log 2>&1
echo "NEW (no TRF file for the genome): exit $?; $(tail -2 cp_none.log | tr '\n' ' ')"
echo T14_DONE
