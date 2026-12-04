#!/bin/bash
#SBATCH -J wga_aln -c 32 --mem=96G -t 12:00:00 -o /scratch/sk4386/molly_final/s22/wga/logs/aln.%j.out
# =============================================================================
# molly_wga_align.sh  -  whole-genome alignment of one assembly pair (minimap2 asm, base-level CIGAR, no --cs)
# NOTES (2026-12-04, owner question: can WGA settle the 2,605 stage-22 copies untraceable by flank windows?)
#  Goal:    place each untraceable copy at its ORTHOLOGOUS place in the 3 other assemblies and call
#           present / empty / other_sequence with the trace's own family test.
#  Data:    4 assemblies (lat, mex, Flat=formosa hap1, Fmex=formosa hap2; run_loci_s22/tables/genomes.tsv),
#           copies run_loci_s22/outside/trace_in.tsv, trace calls run_loci_s22/outside/trace/status.tsv.
#  Method:  minimap2 -x asm10 -c --secondary=no, one alignment per unordered pair (ref=first code);
#           project the bases flanking each copy (start-1, end+1) through the CIGAR; one-to-one = the base is covered
#           by exactly one alignment record on the source side AND the projected base by exactly one on the target side;
#           both ends on one contig/strand, gap in [-50, 50000]; gap sequence tested with ssearch36 (>= 60 bits) as in
#           outside_trace.sh.
#  Wrong if: on the 5,062 traceable copies WGA calls disagree with the flank-window calls (present/empty/other),
#           especially the 88 HiFi-confirmed 'empty' rows; then WGA cannot settle the rest.
#  Control: agreement matrix WGA vs trace on rows the trace placed with both flanks.
# Usage: sbatch molly_wga_align.sh <REF> <QRY> [QRY_CONTIG]   (QRY_CONTIG = toy: only that query contig)
# =============================================================================
set -euo pipefail
trap 'echo "ERR line $LINENO: $BASH_COMMAND" >&2' ERR
W=/scratch/sk4386/molly_final/s22/wga
cd "$W" || exit 1
export PATH=/scratch/sk4386/envs/satwf/bin:/home/sk4386/.conda/envs/bioinfo/bin:/scratch/sk4386/envs/molly/bin:$PATH
export LC_ALL=C TMPDIR=/scratch/sk4386/molly_final/s22/tmp
REF=$1; QRY=$2; QC=${3:-}; PRESET=${PRESET:-asm10}
G=/scratch/sk4386/molly_final/run_loci_s22/tables/genomes.tsv
RF=$(gawk -v c="$REF" '$1==c{print $2}' "$G"); QF=$(gawk -v c="$QRY" '$1==c{print $2}' "$G")
test -s "$RF" && test -s "$QF"
mkdir -p paf
if [ -n "$QC" ]; then
  mkdir -p toy; samtools faidx "$QF" "$QC" > toy/$QRY.$QC.fa; QF=toy/$QRY.$QC.fa; OUT=toy/$REF.$QRY.$QC.$PRESET.paf
else OUT=paf/$REF.$QRY.$PRESET.paf; fi
echo "start $(date) $REF <- $QRY $QC preset $PRESET; minimap2 $(minimap2 --version)"
/usr/bin/time -v minimap2 -x "$PRESET" -c --secondary=no -t "${SLURM_CPUS_PER_TASK:-32}" "$RF" "$QF" > "$OUT.tmp" 2> "$OUT.log"
mv "$OUT.tmp" "$OUT"
gawk '/Elapsed|Maximum resident/' "$OUT.log"
ls -l "$OUT"; echo "end $(date)"
