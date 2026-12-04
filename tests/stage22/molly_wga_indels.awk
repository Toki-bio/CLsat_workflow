# molly_wga_indels.awk - list indels >= MIN bp of PAF records inside a window on either side (for checking single copies).
# Usage: gawk -v SIDE=q|t -v C=<contig> -v A=<start0> -v B=<end0> [-v MIN=30] -f molly_wga_indels.awk pair.paf
# Output: record qname qs qe strand tname ts te blk  then  op len qpos0 tpos0 (query/target position where the indel starts)
BEGIN { FS = OFS = "\t"; if (MIN == "") MIN = 30 }
{
  if (SIDE == "q" && !($1 == C && $3 < B && $4 > A)) next
  if (SIDE == "t" && !($6 == C && $8 < B && $9 > A)) next
  print "REC", $1, $3, $4, $5, $6, $8, $9, $11
  qs = $3; qe = $4; st = $5; ts = $8
  for (i = 13; i <= NF; i++) if (substr($i, 1, 5) == "cg:Z:") cg = substr($i, 6)
  n = split(cg, L, /[MID]/, S); qo = 0; to = 0
  for (i = 1; i < n; i++) {
    len = L[i] + 0; op = S[i]; qp = (st == "+") ? qs + qo : qe - qo; tp = ts + to
    pos = (SIDE == "q") ? qp : tp
    if (op != "M" && len >= MIN && pos >= A - 1000 && pos <= B + 1000) print "  " op, len, qp, tp
    if (op != "D") qo += len; if (op != "I") to += len
  }
}
