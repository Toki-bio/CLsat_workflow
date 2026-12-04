#!/bin/bash
#SBATCH -J t19_views -c 8 --mem=64G -t 03:00:00 -o /scratch/sk4386/molly_final/s22/views_repro/t19.%j.out
# t19: outside_views.py aligns a copy to its tiled consensus in 9-kb pieces (100-kb pieces failed too) when mafft fails on the whole copy
# (molly SFlat00443, 725 kb, MG01: mafft --auto "TOO MANY SEGMENTS", job 34590995). Owner 2026-12-04: "test one first".
#  A. control: copies that align normally (SFlat00732 182 kb, SFlat01477 454 kb, SFlat00005 1.1 kb): old and new code
#     -> every output file byte-identical (the fallback must not touch them).
#  B. SFlat00443 with the new code: views exits 0, stderr names the fallback; the two rows of aln/SFlat00443.fa have
#     equal length; the copy row without gaps == the genome sequence (copy +- 300 bp, on the copy's strand); the
#     consensus row without gaps is made only of the family consensus tiled (each piece starting at its own phase).
# Usage: sbatch t19_views_pieces.sh <new outside_views.py> <old outside_views.py dir>
set -uo pipefail
NEW=$1; OLDD=$2
W=/scratch/sk4386/molly_final/s22/views_repro; T=$W/t19; M=/scratch/sk4386/molly_final/run_loci_s22; O=$M/outside
export PATH=/scratch/sk4386/envs/satwf/bin:/home/sk4386/.conda/envs/bioinfo/bin:$PATH LC_ALL=C
rm -rf -- "$T"; mkdir -p "$T"; cd "$T" || exit 1
P=0; F=0; ok() { echo "PASS $*"; P=$((P+1)); }; bad() { echo "FAIL $*"; F=$((F+1)); }
mkdir new; cp "$NEW" new/outside_views.py
views() {   # $1 script dir, $2 ids file, $3 out dir
    python3 "$1/outside_views.py" --copies "$O/copies.tsv" --positions "$O/positions.tsv" --trace "$O/trace" \
        --genomes "$M/tables/genomes.tsv" --subx /scratch/sk4386/molly_final/s22/molly_family_consensuses.fa \
        --families "$M/tables/families.tsv" --out "$3" --flank-class "$O/ortho/flank_class.tsv" --ids "$2" 2> "$3.err"
}
# A
printf '%s\n' SFlat00732 SFlat01477 SFlat00005 > ctl.txt
t0=$SECONDS; views "$OLDD" ctl.txt A_old; e1=$?; views new ctl.txt A_new; e2=$?; echo "  A: exits $e1 $e2, $((SECONDS - t0)) s"
d=0; n=0
for f in $(cd A_old && find . -type f | sort); do n=$((n+1)); cmp -s "A_old/$f" "A_new/$f" || { echo "  differs: $f"; d=1; }; done
[ "$(cd A_old && find . -type f | wc -l)" = "$(cd A_new && find . -type f | wc -l)" ] || { echo "  file counts differ"; d=1; }
[ $e1 = 0 ] && [ $e2 = 0 ] && [ $d = 0 ] && [ $n -gt 0 ] && ok "A control: old == new ($n files)" || bad "A control"
# B
echo SFlat00443 > big.txt
t0=$SECONDS; /usr/bin/time -v -o B_time.txt bash -c "$(declare -f views); O=$O M=$M views new big.txt B_new"; e=$?
echo "  B: exit $e, $((SECONDS - t0)) s, $(awk '/Maximum resident/{print $NF " kB"}' B_time.txt)"; cat B_new.err | cut -c1-250
[ $e = 0 ] && ok "B views exit 0" || bad "B views exit $e"
awk '/aligned in .* pieces/' B_new.err | awk 'END{exit NR!=1}' && ok "B fallback named on stderr" || bad "B no fallback note"
A=B_new/aln/SFlat00443.fa
if [ -s "$A" ]; then
    read -r c s e strand < <(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; next} $1=="SFlat00443"{print $h["contig"], $h["start0"], $h["end"], $h["strand"]}' "$O/copies.tsv")
    g=$(awk -F'\t' '$1=="Flat"{print $2}' "$M/tables/genomes.tsv")
    ii=""; [ "$strand" = - ] && ii=-i
    samtools faidx $ii "$g" "$c:$((s - 300 + 1))-$((e + 300))" | awk 'NR>1' | tr -d '\n' | tr a-z A-Z > want.txt
    awk '/^>/{n++; next} n==2' "$A" | tr -d '\n-' | tr a-z A-Z > got.txt
    awk '/^>/{n++; next} {l[n]+=length} END{exit !(l[1]==l[2])}' "$A" && ok "B rows of equal length" || bad "B row lengths differ"
    cmp -s want.txt got.txt && ok "B copy row without gaps == genome ($(wc -c < got.txt) bp, strand $strand)" || bad "B copy row != genome ($(wc -c < got.txt) vs $(wc -c < want.txt))"
    # consensus row: every base must continue the family consensus cyclically, except where a new piece starts
    sub=$(awk 'NR==1{s=substr($1,2); sub(/_consensus_tiled$/, "", s); print s}' "$A"); echo "  consensus used: $sub"
    awk -v f="$sub" '/^>/{h=substr($1,2); p=(h==f)} p && !/^>/' /scratch/sk4386/molly_final/s22/molly_family_consensuses.fa | tr -d '\n' | tr a-z A-Z > cons.txt
    [ -s cons.txt ] || echo "  consensus $sub not found by exact name in molly_family_consensuses.fa"
    awk '/^>/{n++; next} n==1' "$A" | tr -d '\n-' | tr a-z A-Z > crow.txt
    awk 'NR==FNR{c=$0; L=length(c); next} {s=$0; restarts=0; i=1; while (i<=length(s)) { best=0
           for (r=1; r<=L; r++) { k=0; while (i+k<=length(s) && substr(s,i+k,1)==substr(c,(r+k-1)%L+1,1)) k++; if (k>best) best=k }
           restarts++; i+=best; if (best==0) { print "base not in consensus at", i; exit 1 } }
         print "  consensus row:", length(s), "bp, consensus", L, "bp, tiled runs", restarts }' cons.txt crow.txt > crun.txt; ce=$?
    cat crun.txt
    nr=$(awk '{print $NF}' crun.txt); np=$(awk '/aligned in/{for(i=1;i<=NF;i++) if($i=="in") print $(i+1)}' B_new.err)
    [ $ce = 0 ] && [ -n "$nr" ] && [ -n "$np" ] && [ "$nr" -le "$np" ] && ok "B consensus row = tiled consensus, $nr runs <= $np pieces" || bad "B consensus row: runs $nr, pieces $np"
else bad "B no alignment file"; fi
echo "== t19: $P passed, $F failed"; echo T19_DONE
