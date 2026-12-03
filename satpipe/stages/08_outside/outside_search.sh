#!/usr/bin/env bash
# =============================================================================
# Stage 22 outside, step a: search one genome, with the catalogue loci masked, for copies of each query
# (doubled family consensuses and doubled dinucleotide-shuffled controls).
#
# The catalogue intervals are replaced by N (bedtools maskfasta), so a hit is a copy OUTSIDE every cataloged
# array. The search is `sear -m -k <query> <genome> 0.25 65 0` (SINEderella), as in the one-off run of the CLsat
# revision (2026-11-11, results_revision/solos/scripts/10_search.sh), which this script parameterises.
#
# Usage: outside_search.sh <code> <genome.fa> <loci.tsv> <queries_dir> <out_dir>
#   loci.tsv     locus_master format: id contig start0 end code ... (only rows of <code> are masked)
#   queries_dir  one FASTA per query (<name>.fa), already doubled
# Output: <out_dir>/<code>.<query>.bed (sear BED of hits), <out_dir>/<code>.loci.bed, <out_dir>/<code>.genome
# Environment: SEAR [sear], SEAR_ARGS ["0.25 65 0"], CONTIGS (space-separated contig names; toy runs only), WORK [<out_dir>/work]
# A query whose <code>.<query>.bed exists with a matching <code>.<query>.key (query sequence, masked loci, sear
# arguments, genome) is skipped (the BED is moved in only when sear succeeded), so a stopped run resumes and a run with
# other inputs searches again.
# Tools: sear, samtools, bedtools, gawk.
# =============================================================================
set -euo pipefail
[[ $# -eq 5 ]] || { echo "Usage: $0 <code> <genome.fa> <loci.tsv> <queries_dir> <out_dir>" >&2; exit 1; }
CODE=$1; G=$2; LOCI=$3; Q=$4; OUT=$5
SEAR=${SEAR:-sear}; SEAR_ARGS=${SEAR_ARGS:-0.25 65 0}; CONTIGS=${CONTIGS:-}
for t in "$SEAR" samtools bedtools gawk; do command -v "$t" > /dev/null || { echo "$t not in PATH" >&2; exit 1; }; done
[[ -s "$G" ]] || { echo "genome missing: $G" >&2; exit 1; }
export LC_ALL=C
mkdir -p "$OUT"; OUT=$(cd "$OUT" && pwd -P)
abs() { printf '%s/%s\n' "$(cd "$(dirname "$1")" && pwd -P)" "$(basename "$1")"; }   # inputs before the cd below
G=$(abs "$G"); LOCI=$(abs "$LOCI"); Q=$(cd "$Q" && pwd -P)
W=${WORK:-$OUT/work}/$CODE; mkdir -p "$W"; cd "$W" || exit 1
# a stopped earlier run leaves sear's intermediates here; sear would pick them up (stale .fai of split parts)
rm -f ./*.2k.bnk ./*.2k.part_* ./*_temp_clean.* ./*.stripped.genome ./"${CODE:0:3}"-*.bed ./"${CODE:0:3}"-*.bnk
if [[ -n "$CONTIGS" ]]; then samtools faidx "$G" $CONTIGS > src.fa; SRC=src.fa; else SRC=$G; fi
if [[ -n "$CONTIGS" || ! -s "$SRC.fai" ]]; then samtools faidx "$SRC"; fi   # src.fa is rebuilt above: index it again
gawk -F'\t' -v OFS='\t' -v c="$CODE" 'FNR==NR { ok[$1] = 1; next } $5 == c && ($2 in ok) { print $2, $3, $4, $1 }' \
    "$SRC.fai" "$LOCI" | sort -k1,1 -k2,2n > loci.bed
cp loci.bed "$OUT/$CODE.loci.bed"; cut -f1,2 "$SRC.fai" > "$OUT/$CODE.genome"
bedtools maskfasta -fi "$SRC" -bed loci.bed -fo "$CODE.fa"
samtools faidx "$CODE.fa"
echo "$CODE masked loci: $(wc -l < loci.bed)  bp: $(gawk '{ s += $3 - $2 } END { print s + 0 }' loci.bed)"
# resume key: a finished query is reused only when its query sequence, the masked loci, the sear arguments and the
# genome (path, size, time) are the same as when it was made; otherwise it is searched again
gkey=$(stat -L -c '%n %s %Y' "$SRC" 2> /dev/null || echo "$SRC")
for qf in "$Q"/*x2.fa; do                                   # queries only (outside_queries.sh: <name>x2.fa)
    q=$(basename "$qf" .fa)
    key=$(cat "$qf" loci.bed | md5sum | cut -d' ' -f1)" $SEAR_ARGS $gkey"
    if [[ -f "$OUT/$CODE.$q.bed" && -f "$OUT/$CODE.$q.key" && "$(cat "$OUT/$CODE.$q.key")" == "$key" ]]; then
        echo "$CODE $q done before"; continue
    fi
    rm -f "$OUT/$CODE.$q.bed" "$OUT/$CODE.$q.key"
    cp "$qf" "$q.fa"
    # shellcheck disable=SC2086
    "$SEAR" -m -k "$q.fa" "$CODE.fa" $SEAR_ARGS > "sear.$q.log" 2>&1 || { echo "sear failed for $q" >&2; tail -5 "sear.$q.log" >&2; exit 1; }
    o="${CODE:0:3}-$q.bed"                                      # sear names its output by the first 3 letters of the genome file
    [[ -f "$o" ]] || { echo "no sear output $o" >&2; ls >&2; exit 1; }
    mv "$o" "$OUT/$CODE.$q.bed"; printf '%s\n' "$key" > "$OUT/$CODE.$q.key"; rm -f "${CODE:0:3}-$q.bnk"
    echo "$CODE $q hits $(wc -l < "$OUT/$CODE.$q.bed")"
done
# no GB-scale intermediates are kept (the masked genome and sear's parts)
rm -f ./*.2k.bnk ./*.2k.part_* "$CODE.fa" "$CODE.fa.fai" ./*_temp_clean.* src.fa src.fa.fai ./*.stripped.genome
