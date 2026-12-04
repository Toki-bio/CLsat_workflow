# molly_wga_project.awk - project copy-flanking bases through a minimap2 PAF (cg:Z: CIGAR), both directions.
# Usage: gawk -v REF=<code of PAF target side> -v QRY=<code of PAF query side> -f molly_wga_project.awk points.tsv pair.paf
# points.tsv: id src contig pos0 LR family   (pos0 0-based; L = base before the copy, R = base after)
# Output (one line per alignment record covering a point; several lines = source-side depth > 1):
#   id src tgt LR src_contig pos0 tgt_contig tgt_pos0 strand blocklen mapq in_gap(0/1)
# A point inside an indel gets the aligned base before (first point in alignment order) or after (second) the indel.
BEGIN { FS = OFS = "\t" }
FNR == NR {
  if ($2 == REF) side = "t"; else if ($2 == QRY) side = "q"; else next
  k = side SUBSEP $3; np[k]++; P[k, np[k]] = FNR
  pid[FNR] = $1; psrc[FNR] = $2; pc[FNR] = $3; ppos[FNR] = $4 + 0; pty[FNR] = $5
  next
}
{
  qn = $1; qs = $3 + 0; qe = $4 + 0; st = $5; tn = $6; ts = $8 + 0; te = $9 + 0; bl = $11; mq = $12
  nq = 0; nt = 0; delete Q; delete T; delete off
  kq = "q" SUBSEP qn
  for (j = 1; j <= np[kq]; j++) { r = P[kq, j]; p = ppos[r]
    if (p >= qs && p < qe) { off[r] = (st == "+") ? p - qs : qe - 1 - p; Q[++nq] = r } }
  kt = "t" SUBSEP tn
  for (j = 1; j <= np[kt]; j++) { r = P[kt, j]; p = ppos[r]
    if (p >= ts && p < te) { off[r] = p - ts; T[++nt] = r } }
  if (!nq && !nt) next
  # sort each list by offset along its own axis (insertion sort; lists are short)
  for (i = 2; i <= nq; i++) { x = Q[i]; j = i - 1; while (j >= 1 && off[Q[j]] > off[x]) { Q[j + 1] = Q[j]; j-- }; Q[j + 1] = x }
  for (i = 2; i <= nt; i++) { x = T[i]; j = i - 1; while (j >= 1 && off[T[j]] > off[x]) { T[j + 1] = T[j]; j-- }; T[j + 1] = x }
  cg = ""; for (i = 13; i <= NF; i++) if (substr($i, 1, 5) == "cg:Z:") { cg = substr($i, 6); break }
  if (cg == "") { print "no cg tag in record " FNR > "/dev/stderr"; exit 1 }
  n = split(cg, L, /[MID]/, S)
  qo = 0; to = 0; iq = 1; it = 1
  for (i = 1; i < n || (i == n && S[i] != ""); i++) {
    len = L[i] + 0; op = S[i]
    if (op == "M") {
      while (iq <= nq && off[Q[iq]] < qo + len) { r = Q[iq++]; emit(r, REF, tn, ts + to + (off[r] - qo), 0) }
      while (it <= nt && off[T[it]] < to + len) { r = T[it++]; o = qo + (off[r] - to); emit(r, QRY, qn, (st == "+") ? qs + o : qe - 1 - o, 0) }
      qo += len; to += len
    } else if (op == "I") {          # query-only bases
      while (iq <= nq && off[Q[iq]] < qo + len) { r = Q[iq++]; first = ((pty[r] == "L") == (st == "+")); emit(r, REF, tn, first ? ts + to - 1 : ts + to, 1) }
      qo += len
    } else if (op == "D") {          # target-only bases
      while (it <= nt && off[T[it]] < to + len) { r = T[it++]; o = (pty[r] == "L") ? qo - 1 : qo; emit(r, QRY, qn, (st == "+") ? qs + o : qe - 1 - o, 1) }
      to += len
    }
    if (iq > nq && it > nt) break
  }
}
function emit(r, tgt, tc, tp, g) { print pid[r], psrc[r], tgt, pty[r], pc[r], ppos[r], tc, tp, st, bl, mq, g }
