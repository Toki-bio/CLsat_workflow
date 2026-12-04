#!/bin/bash
#SBATCH -J wga_unal -c 2 --mem=8G -t 1:00:00 -o /scratch/sk4386/molly_final/s22/wga/logs/unal.%j.out
set -euo pipefail
trap 'echo "ERR line $LINENO" >&2' ERR
W=/scratch/sk4386/molly_final/s22/wga; cd "$W" || exit 1
export LC_ALL=C
G=/scratch/sk4386/molly_final/run_loci_s22/tables/genomes.tsv; TI=/scratch/sk4386/molly_final/run_loci_s22/outside/trace_in.tsv
: > cls/unaligned_context.tsv
for p in lat_mex lat_Flat lat_Fmex mex_Flat mex_Fmex Flat_Fmex; do a=${p%_*}; b=${p#*_}
  fa=$(gawk -v c=$a '$1==c{print $2}' $G).fai; fb=$(gawk -v c=$b '$1==c{print $2}' $G).fai
  gawk -v REF=$a -v QRY=$b -f scripts/molly_wga_unaligned.awk $fa $fb $TI cls/$p/wga_status.tsv paf/$a.$b.asm10.paf >> cls/unaligned_context.tsv
done
echo done
