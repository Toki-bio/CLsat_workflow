# molly_wga_unaligned.awk - for 'unaligned' rows: the uncovered stretch around the copy on the source side.
# Usage: gawk -v REF=<code> -v QRY=<code> -f molly_wga_unaligned.awk <assembly.fai of src REF> <fai of QRY> trace_in.tsv wga_status.tsv pair.paf
#   (files: 1 = fai of REF, 2 = fai of QRY, 3 = trace_in, 4 = wga_status, 5 = PAF)
# Output: id src tgt contig start1 end uncovered_left_bp uncovered_right_bp dist_contig_end
#   uncovered_left = bases from the copy start back to the end of the nearest alignment block on the source side (-1 none)
BEGIN { FS = OFS = "\t" }
ARGIND == 1 { lenR[$1] = $2; next }
ARGIND == 2 { lenQ[$1] = $2; next }
ARGIND == 3 { c[$1] = $3; s[$1] = $4; e[$1] = $5; next }
ARGIND == 4 { if ($4 == "unaligned") { n++; id[n] = $1; src[n] = $2; tg[n] = $3; side[n] = ($2 == REF) ? "t" : "q"; ul[n] = -1; ur[n] = -1 }; next }
{
  for (i = 1; i <= n; i++) {
    x = id[i]; if (side[i] == "q") { cc = $1; a = $3; b = $4 } else { cc = $6; a = $8; b = $9 }
    if (cc != c[x]) continue
    if (b <= s[x] - 1) { d = s[x] - 1 - b; if (ul[i] < 0 || d < ul[i]) ul[i] = d }
    if (a >= e[x])     { d = a - e[x];     if (ur[i] < 0 || d < ur[i]) ur[i] = d }
  }
}
END {
  for (i = 1; i <= n; i++) { x = id[i]; L = (side[i] == "q") ? lenQ[c[x]] : lenR[c[x]]
    de = (s[x] - 1 < L - e[x]) ? s[x] - 1 : L - e[x]
    print x, src[i], tg[i], c[x], s[x], e[x], ul[i], ur[i], de }
}
