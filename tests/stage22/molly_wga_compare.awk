# molly_wga_compare.awk - join WGA calls with the flank-window trace calls, per (copy, target).
# Usage: gawk -f molly_wga_compare.awk run_loci_s22/outside/trace/status.tsv wga_status.tsv [more wga_status.tsv ...]
# Output (stdout): id src tgt group trace_status wga_status gap_trace gap_wga clsat_trace clsat_wga pos_match
#   group = untraceable (all 3 trace rows nonunique/nonunique) or traceable
#   pos_match (rows where both methods placed the copy): 1 if the WGA place lies on the trace's contig and its ends
#   are within 1 kb of the trace's projected ends, else 0; NA otherwise
BEGIN { FS = OFS = "\t" }
FILENAME == ARGV[1] {
  k = $1 SUBSEP $5; ts[k] = $8; tg[k] = $9; tc[k] = $10; hL[k] = $6; hR[k] = $7
  if (!($6 == "nonunique" && $7 == "nonunique")) trc[$1] = 1
  seen[$1] = 1; next
}
FNR == 1 { next }
{
  k = $1 SUBSEP $3; if (!(k in ts)) { print "no trace row for " $1 " " $3 > "/dev/stderr"; exit 1 }
  pm = "NA"
  if (split(hL[k], a, ":") == 4 && split(hR[k], b, ":") == 4 && $7 != "NA") {
    pm = 0
    if (a[1] == $7 && b[1] == $7) {
      lo = (a[2] < b[2]) ? a[2] : b[2]; hi = (a[2] < b[2]) ? b[2] : a[2]
      if (abs(lo - ($8 - 1)) <= 1000 && abs(hi - ($9 + 1)) <= 1000) pm = 1
    }
  }
  print $1, $2, $3, (($1 in trc) ? "traceable" : "untraceable"), ts[k], $4, tg[k], $5, tc[k], $6, pm
}
function abs(x) { return x < 0 ? -x : x }
