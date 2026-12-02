#!/usr/bin/env bash
# Read-only look-up of the inputs for the views port test on Monsoon.
set -euo pipefail
B=/scratch/sk4386/satpipe_final
ls $B/run_gb_v2/tables/ | head -50
ls -d $B/run_gb_v2/subfamily* $B/run_gb_v2/*/subx* $B/run_gb_v2/*/*anchor* 2>/dev/null || true
ls $B/solos/tables/full/ortho/ 2>/dev/null | head || true
md5sum $B/solos/views/cons.fa $B/fig1b_rotated.fasta $B/solos/views/solo_positions.tsv
ls $B/stage22_test/run_gb_v2_s22 | head -30
