#!/bin/bash
#SBATCH -J wga_jct -c 16 --mem=16G -t 4:00:00 -o /scratch/sk4386/molly_final/s22/wga/logs/jct.%j.out
# molly_wga_junction.sh - independent check of WGA calls, without the WGA CIGAR: blastn of source sequence against the
# target place (WGA region +- 2 kb).
#   with  = source copy + 150 bp each side; passes if one HSP covers >= 90 % of it at >= 85 % identity (copy present
#           with its own flanks attached)
#   without = source 150 bp left + 150 bp right, copy removed; passes if one HSP covers >= 270 of 300 bp at >= 85 %
#           (target has the two flanks joined = copy absent)
# Usage: sbatch molly_wga_junction.sh   (all rows of cls/*/wga_status.tsv with status present, empty or other_sequence)
# Output: cls/junction.tsv  id src tgt wga_status with_pass without_pass
set -euo pipefail
trap 'echo "ERR line $LINENO: $BASH_COMMAND" >&2' ERR
W=/scratch/sk4386/molly_final/s22/wga; cd "$W" || exit 1
export PATH=/scratch/sk4386/envs/satwf/bin:/home/sk4386/.conda/envs/bioinfo/bin:/scratch/sk4386/envs/molly/bin:$PATH
export LC_ALL=C TMPDIR=/scratch/sk4386/molly_final/s22/tmp
G=/scratch/sk4386/molly_final/run_loci_s22/tables/genomes.tsv
TI=/scratch/sk4386/molly_final/run_loci_s22/outside/trace_in.tsv
cat > "$TMPDIR/jct_one.sh" <<'EOS'
set -euo pipefail
id=$1; src=$2; tgt=$3; st=$4; sf=$5; sc=$6; s=$7; e=$8; tf=$9; tc=${10}; a1=${11}; a2=${12}
d=$TMPDIR/jct.$id.$tgt; mkdir -p "$d"
lo=$(( (a1<a2?a1:a2) - 2000 )); hi=$(( (a1>a2?a1:a2) + 2000 )); [ $lo -lt 1 ] && lo=1
samtools faidx "$tf" "$tc:$lo-$hi" > "$d/t.fa"
l1=$((s-150)); [ $l1 -lt 1 ] && l1=1
samtools faidx "$sf" "$sc:$l1-$((e+150))" > "$d/w.fa"
{ echo ">wo"; samtools faidx "$sf" "$sc:$l1-$((s-1))" "$sc:$((e+1))-$((e+150))" | gawk '!/^>/{printf "%s", $0} END{print ""}'; } > "$d/o.fa"
qw=$(gawk '!/^>/{n+=length($0)} END{print n}' "$d/w.fa"); qo=$(gawk '!/^>/{n+=length($0)} END{print n}' "$d/o.fa")
pw=$(blastn -query "$d/w.fa" -subject "$d/t.fa" -outfmt '6 pident length qstart qend' -evalue 1e-5 | gawk -v q=$qw '$1>=85 && $4-$3+1>=0.9*q{p=1} END{print p+0}')
po=$(blastn -query "$d/o.fa" -subject "$d/t.fa" -outfmt '6 pident length qstart qend' -evalue 1e-5 | gawk -v q=$qo '$1>=85 && $4-$3+1>=0.9*q{p=1} END{print p+0}')
rm -rf "$d"
printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$id" "$src" "$tgt" "$st" "$pw" "$po"
EOS
gawk -F'\t' -v OFS='\t' 'FILENAME==ARGV[1]{f[$1]=$2; next} FILENAME==ARGV[2]{c[$1]=$3; s[$1]=$4; e[$1]=$5; next}
  FNR>1 && ($4=="present"||$4=="empty"||$4=="other_sequence") { print $1,$2,$3,$4,f[$2],c[$1],s[$1],e[$1],f[$3],$7,$8,$9 }' \
  "$G" "$TI" cls/*/wga_status.tsv > cls/junction_in.tsv
echo "rows $(gawk 'END{print NR}' cls/junction_in.tsv) start $(date)"
xargs -P 16 -L 1 bash "$TMPDIR/jct_one.sh" < cls/junction_in.tsv > cls/junction.tsv
test "$(gawk 'END{print NR}' cls/junction_in.tsv)" -eq "$(gawk 'END{print NR}' cls/junction.tsv)"
rm -f "$TMPDIR/jct_one.sh"
echo "end $(date)"
