#!/bin/bash
#SBATCH -J s22_preview4 -c 8 --mem=16G -t 3:00:00 -o /scratch/sk4386/satpipe_final/stage22_test/tp4.%j.out
set -euo pipefail
trap 'echo "ERR line $LINENO" >&2' ERR
T=/scratch/sk4386/satpipe_final/stage22_test; REPO=/scratch/sk4386/satpipe_final/stage22_test/repo_4c83738; RUN=$T/run_gb_v2_view0; O=$RUN/outside; G=/scratch/sk4386/satpipe_final/run_gb_v2
export PATH=$REPO/bin:/scratch/sk4386/envs/satwf/bin:/home/sk4386/.conda/envs/bioinfo/bin:$PATH TMPDIR=$T/tmp LC_ALL=C
S7=$REPO/satpipe/stages/07_post_catalogue
cd $T || exit 1
# 1. control: stage-20 defaults unchanged
rm -rf $T/c20; mkdir -p $T/c20
python3 $S7/candidate_scan.py $G/candidates/candidates.tsv $G/tables/genomes.tsv $G/tables/families.tsv $T/c20 --flank 600 > $T/c20.log 2>&1
python3 $S7/candidate_flank5k.py $T/c20 $G/tables/genomes.tsv $G/tables/families.tsv --sat-bits 50 >> $T/c20.log 2>&1
python3 $S7/candidate_subsubfamily.py $T/c20 $G/tables/genomes.tsv $G/tables/families.tsv $G/tables/subx $G/tables/members.tsv --already-doubled --confident-delta 10 >> $T/c20.log 2>&1
for f in candidates_summary.json CAND_CLsat1.bits.tsv CAND_CLsat2.bits.tsv CAND_CLsat3.bits.tsv CAND_CLsat4.bits.tsv CAND_FLANK.bits.tsv; do cmp -s $G/candidates/$f $T/c20/$f && echo "STAGE20 $f IDENTICAL" || echo "STAGE20 $f DIFFER"; done
# 2. copies with one-monomer windows
rm -rf $O/scan.old; mv $O/scan $O/scan.old; mkdir -p $O/scan; cp $O/scan.old/flags.tsv $O/scan/
python3 $S7/candidate_scan.py $O/scan_in.tsv $RUN/tables/genomes.tsv $RUN/tables/families.tsv $O/scan --flank 600 --win-mono 1 --cover-end > $O/scan.log 2>&1
python3 $S7/candidate_flank5k.py $O/scan $RUN/tables/genomes.tsv $RUN/tables/families.tsv --sat-bits 50 --win-mono 1 >> $O/scan.log 2>&1
python3 $REPO/satpipe/stages/08_outside/outside_call.py $O/scan $T/copies $RUN/tables/families.tsv --confident-delta 10
rm -rf $T/viewer_preview4
satpipe viewer $RUN --out $T/viewer_preview4
echo TP4_DONE
