#!/usr/bin/env bash
# =============================================================================
# Stage 22 outside, step f2: are the strand junctions real in the animal, or assembly joins?
# The animal's own long reads are mapped (minimap2 -x map-hifi -c --secondary=no) to windows of +-FLANK bp around each
# point (junctions and controls, outside_points.py). A point is crossed by a read when one alignment runs from SPAN bp
# before to SPAN bp after it at >= MIN_ID identity (PAF matches / block length).
# Port of the one-off solo_orth_2026-11-18/junction_reads.sh (KIT, CLsat revision, 2026-12-01): same rules and
# commands; reads from a table instead of fixed paths. Assembly codes whose read lists are the same (two haplotypes of
# one animal) share one mapping, as the one-off did per animal.
#
# Usage: outside_junction_reads.sh <points.tsv> <genomes.tsv> <reads.tsv> <out_dir>
#   points.tsv  name code contig pos1 kind          genomes.tsv  code fasta (indexed)
#   reads.tsv   code <TAB> read file (.bam: samtools fastq; else FASTQ/FASTA, gz allowed); several lines per code
# Output: <out_dir>/crossing.tsv  point code kind crossing_reads reads_touching  (points of codes with reads only)
# Environment: THREADS [32], NREADS [0 = all; else the first N reads of each set (4-line FASTQ records), for toy runs], FLANK [5000],
#              SPAN [1000], MIN_ID [0.98]
# Tools: minimap2, samtools, gawk.
# =============================================================================
set -euo pipefail
[[ $# -eq 4 ]] || { echo "Usage: $0 <points.tsv> <genomes.tsv> <reads.tsv> <out_dir>" >&2; exit 1; }
IN=$1; GENOMES=$2; READS=$3; OUT=$4
T=${THREADS:-32}; NR=${NREADS:-0}; FLANK=${FLANK:-5000}; SPAN=${SPAN:-1000}; MIN_ID=${MIN_ID:-0.98}
for t in minimap2 samtools gawk; do command -v "$t" > /dev/null || { echo "$t not in PATH" >&2; exit 1; }; done
export LC_ALL=C
mkdir -p "$OUT"
declare -A GF=() RL=() AN=()
while IFS=$'\t' read -r code g; do [[ -n "$code" && "${code:0:1}" != "#" ]] && GF[$code]=$g; done < "$GENOMES"
while IFS=$'\t' read -r code f; do [[ -n "$code" && "${code:0:1}" != "#" ]] && RL[$code]+="$f "; done < "$READS"
# read group (animal) = the read list; named after the first code that has it
declare -A GROUP=(); ANS=()
while IFS=$'\t' read -r code _; do
    [[ -n "${RL[$code]:-}" ]] || continue
    key=${RL[$code]}
    [[ -n "${GROUP[$key]:-}" ]] || { GROUP[$key]=$code; ANS+=("$code"); }
    AN[$code]=${GROUP[$key]}
done < "$GENOMES"
if [[ ${#ANS[@]} -eq 0 ]]; then                                 # (bash 4.3 treats an empty "${ANS[@]}" as unbound)
    printf 'point\tasm\tkind\tcrossing_reads\treads_touching\n' > "$OUT/crossing.tsv"; echo "no reads for any code"; exit 0
fi
for an in "${ANS[@]}"; do : > "$OUT/ref.$an.fa"; : > "$OUT/off.$an.tsv"; done
# reference windows per animal (name|code|kind; offset of the point in the window)
while IFS=$'\t' read -r name a c p kind; do
    an=${AN[$a]:-}; [[ -n "$an" ]] || continue
    L=$(gawk -v c="$c" '$1 == c { print $2 }' "${GF[$a]}.fai")
    [[ -n "$L" ]] || { echo "point $name: contig $c not in the $a genome" >&2; exit 1; }
    s=$((p - FLANK)); [ $s -lt 1 ] && s=1; e=$((p + FLANK)); [ $e -gt "$L" ] && e=$L
    id="${name}|${a}|${kind}"
    { echo ">$id"; samtools faidx "${GF[$a]}" "$c:$s-$e" | gawk 'NR > 1'; } >> "$OUT/ref.$an.fa"
    printf '%s\t%d\n' "$id" $((p - s + 1)) >> "$OUT/off.$an.tsv"
done < "$IN"
reads_of() {   # stream every read of one animal as FASTQ/FASTA
    local f
    for f in $1; do
        case $f in
            *.bam) samtools fastq "$f" 2> /dev/null || return 1 ;;
            *.gz) gzip -dc "$f" || return 1 ;;
            *) cat "$f" || return 1 ;;
        esac
    done
}
PIDS=()
for an in "${ANS[@]}"; do
    [ -s "$OUT/ref.$an.fa" ] || continue
    (
        if [ "$NR" -gt 0 ]; then set +o pipefail; reads_of "${RL[$an]}" | gawk -v n=$((NR * 4)) 'NR > n { exit } { print }'; set -o pipefail
        else reads_of "${RL[$an]}"; fi \
            | minimap2 -x map-hifi -c --secondary=no -t "$T" "$OUT/ref.$an.fa" - 2> /dev/null > "$OUT/map.$an.paf"
        echo "$an mapped $(wc -l < "$OUT/map.$an.paf")" >&2
    ) &
    PIDS+=("$!:$an")
done
# a failed read stream or minimap2 must stop the step: an empty PAF would read as "no crossing reads"
for p in ${PIDS[@]+"${PIDS[@]}"}; do wait "${p%%:*}" || { echo "mapping failed for ${p#*:}" >&2; exit 1; }; done
printf 'point\tasm\tkind\tcrossing_reads\treads_touching\n' > "$OUT/crossing.tsv"
for an in "${ANS[@]}"; do
    [ -s "$OUT/off.$an.tsv" ] || continue
    gawk -F'\t' -v S="$SPAN" -v M="$MIN_ID" 'FNR == NR { off[$1] = $2; next }
      { o = off[$6]; if (o == "") next; if (!(($6, $1) in t1)) { t1[$6, $1] = 1; touch[$6]++ }   # reads, not PAF lines
        if ($8 <= o - S && $9 >= o + S && $10 / $11 >= M && !(($6, $1) in c1)) { c1[$6, $1] = 1; cross[$6]++ } }
      END { for (k in off) { split(k, x, "|"); printf "%s\t%s\t%s\t%d\t%d\n", x[1], x[2], x[3], cross[k], touch[k] } }' \
        "$OUT/off.$an.tsv" "$OUT/map.$an.paf" >> "$OUT/crossing.tsv"
done
echo "points checked: $(( $(wc -l < "$OUT/crossing.tsv") - 1 ))"
