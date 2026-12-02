#!/bin/bash
# stage 22 port regression on KIT: trace + junction reads vs the one-off (solo_orth_2026-11-18), 2026-12-02
set -euo pipefail
trap 'echo "ERR line $LINENO" >&2' ERR
D=/data/V/toki/clsat_map/stage22_port_test; O=/data/V/toki/clsat_map/solo_orth_2026-11-18
cd "$D" || exit 1
export PATH=/data/V/toki/bin:$PATH LC_ALL=C
: > genomes.tsv; for a in val mix unv unn armf armm; do printf '%s\t%s\n' $a $O/genomes/$a.fa >> genomes.tsv; done
R=/data/V/toki/Darevskia_reads
printf '%s\t%s\n' val $R/valentini/Dv3_m64267e_220814_113620.hifi_reads.bam mix $R/mixta/Dm1_m64268e_220815_162654.hifi_reads.bam \
  armf $R/armeniaca/Da2_m64291e_220815_222343.hifi_reads.bam armf $R/armeniaca/met/Da2_m64268e_221111_054843.hifi_reads.bam \
  armm $R/armeniaca/Da2_m64291e_220815_222343.hifi_reads.bam armm $R/armeniaca/met/Da2_m64268e_221111_054843.hifi_reads.bam \
  unv $R/unisexualis/Du1_m64268e_220210_122610.hifi.bam unn $R/unisexualis/Du1_m64268e_220210_122610.hifi.bam > reads.tsv
echo "trace start $(date)"
THREADS=24 bash outside_trace.sh $O/dispersed.tsv genomes.tsv $O/q $O/db tr 2> trace.err
for f in status.tsv regions.tsv flanks_used.tsv; do cmp -s $O/out_all/$f tr/$f && echo "TRACE $f IDENTICAL" || echo "TRACE $f DIFFER"; done
n=0; d=0; for f in $O/out_all/aln/*.aln.fa; do n=$((n+1)); cmp -s $f tr/aln/$(basename $f) || d=$((d+1)); done; echo "TRACE aln $n files, $d differ"
echo "reads start $(date)"
THREADS=32 bash outside_junction_reads.sh $O/jr_points.tsv genomes.tsv reads.tsv jr 2> jr.err
cmp <(sort $O/jr_all/crossing.tsv) <(sort jr/crossing.tsv) && echo "JR crossing IDENTICAL" || echo "JR crossing DIFFER"
echo "ALL_DONE $(date)"
