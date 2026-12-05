#!/bin/bash
# q3_regions.sh: Q3 check (2026-12-05). For positions P308 and P874, cut the same genomic region from every assembly
# (trace windows +-200 bp, oriented to the mex strand), align them (mafft localpair, 1 thread), and write a BED for
# ViewAlign (chrom = row name, ungapped row coordinates): every satellite locus from copies.tsv that overlaps the region,
# and the place between the flank anchors that the trace found for the tested mex satellite locus (status.tsv).
set -euo pipefail
export PATH=/home/sk4386/.conda/envs/bioinfo/bin:$PATH
R=/scratch/sk4386/molly_final/run_loci_s22
OUT=/scratch/sk4386/molly_final/s22/q3; mkdir -p $OUT; cd $OUT
G=$R/tables/genomes.tsv; C=$R/outside/copies.tsv
# spec: position row_asm contig start end strand(relative to mex)
cat > spec.tsv <<'S'
P308	lat	ptg000013l	42463163	42464481	-
P308	Flat	h1tg000015l	2851332	2852620	+
P308	Fmex	h2tg000042l	9805623	9807111	-
P308	mex	ptg000006l	2945398	2947126	+
P874	Flat	h1tg000058l	231966	233557	-
P874	Fmex	h2tg000008l	26438194	26439504	+
P874	mex	ptg000050l	25322847	25324438	+
S
# marks: position asm contig left_anchor right_anchor label (anchors = inner flank ends, 1-based)
cat > marks.tsv <<'S'
P308	lat	ptg000013l	42463902	42463967	Smex00301_place_64bp_other_sequence
P308	Flat	h1tg000015l	2851856	2851881	Smex00301_place_24bp_empty
P308	Fmex	h2tg000042l	9806362	9806587	Smex00301_place_224bp_present
P308	mex	ptg000006l	2945897	2946627	Slat00563_place_in_mex_729bp
P874	Flat	h1tg000058l	232952	232975	Smex01822_place_22bp_empty
P874	Fmex	h2tg000008l	26438693	26438716	Smex01822_place_22bp_empty
P874	Fmex	h2tg000008l	26438960	26439005	Smex01823_place_44bp_place_uncertain
P874	mex	ptg000050l	25323346	25323939	SFmex00360_place_in_mex_592bp
S
for P in P308 P874; do
  : > $P.fa; : > $P.bed
  echo "track name=\"$P satellite loci and trace places\"" >> $P.bed
  gawk -F'\t' -v P=$P '$1==P' spec.tsv | while IFS=$'\t' read -r p a ctg s e st; do
    fa=$(gawk -F'\t' -v a=$a '$1==a{print $2}' $G)
    name="${a}_${ctg}_${s}-${e}"; if [ $st = - ]; then name=${name}_rc; fi
    if [ $st = - ]; then samtools faidx -i "$fa" "$ctg:$s-$e"; else samtools faidx "$fa" "$ctg:$s-$e"; fi \
      | gawk -v n=$name 'NR==1{print ">" n; next}{print}' >> $P.fa
    # satellite loci overlapping the region
    gawk -F'\t' -v OFS='\t' -v a=$a -v c=$ctg -v s=$s -v e=$e -v st=$st -v n=$name \
      'NR>1 && $3==a && $4==c && $6>=s && $5<e { b0=$5; b1=$6; if (b0 < s-1) b0 = s-1; if (b1 > e) b1 = e
         if (st == "+") { x = b0 - (s-1); y = b1 - (s-1) } else { x = e - b1; y = e - b0 }
         print n, x, y, $1 " " $14 " " $7 "bp " $15 "%", 0, ".", x, y, "255,179,0" }' $C >> $P.bed
    gawk -F'\t' -v OFS='\t' -v P=$P -v a=$a -v c=$ctg -v s=$s -v e=$e -v st=$st -v n=$name \
      '$1==P && $2==a && $3==c { l = ($4 < $5) ? $4 : $5; r = ($4 < $5) ? $5 : $4; b0 = l; b1 = r - 1; if (b1 <= b0) b1 = b0 + 1
         if (st == "+") { x = b0 - (s-1); y = b1 - (s-1) } else { x = e - b1; y = e - b0 }
         print n, x, y, $6, 0, ".", x, y, "0,114,178" }' marks.tsv >> $P.bed
  done
  mafft --localpair --maxiterate 1000 --thread 1 --quiet $P.fa > $P.aln.fa
  gawk '/^>/{if(n)print h, n; h=$0; n=0; next}{n+=length($0)}END{print h, n}' $P.aln.fa
  cat $P.bed
done
