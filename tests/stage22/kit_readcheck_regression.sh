#!/bin/bash
# copy read check port vs one-off rc_107 on the P01 copies (2026-12-02)
set -euo pipefail
trap 'echo "ERR line $LINENO" >&2' ERR
D=/data/V/toki/clsat_map/stage22_port_test; O=/data/V/toki/clsat_map/solo_orth_2026-11-18
cd "$D" || exit 1
export PATH=/data/V/toki/bin:$PATH LC_ALL=C
printf '%s\n' Sval00049 Sunv00151 Sarmf00007 > rc_ids.txt
gawk 'FNR==NR{w[$1]=1;next} ($1 in w)' rc_ids.txt $O/rc_ids107.txt | wc -l
echo "rc start $(date)"
DROP=$O/drop_words.txt bash outside_readcheck.sh rc_ids.txt $O/all107.tsv $O/out_107 $O/q genomes.tsv reads.tsv rc 2> rc.err
gawk -F'\t' 'FNR==NR{w[$1]=1;next} FNR>1 && ($2 in w)' rc_ids.txt $O/rc_107/reads.tsv | cut -f2- | sort > old.rows
gawk -F'\t' 'FNR>1' rc/reads.tsv | cut -f2- | sort > new.rows
echo "rows old $(wc -l < old.rows) new $(wc -l < new.rows)"
cmp -s old.rows new.rows && echo "RC rows IDENTICAL" || { echo "RC rows DIFFER"; diff old.rows new.rows | head; }
echo "RC_DONE $(date)"
