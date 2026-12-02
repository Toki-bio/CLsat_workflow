#!/usr/bin/env bash
# =============================================================================
# Stage 22 outside, step e1b: orthologous positions of the copies = connected components of the copy flank pairs
# (stage-19 script run on the copies, <ortho_dir>/ortho_pairs.tsv). Positions are numbered P01, P02, ... in the order
# of their sorted member lists (the one-off results_revision/solos/scripts/40_analyse.py, CLsat revision 2026-11-11).
# Usage: outside_positions.sh <copies.tsv> <copy_pairs.tsv> <catalogue_pairs.tsv> <genomes.tsv> <out.tsv>
#   copies.tsv           outside_classify.sh output (id ... class)
#   copy_pairs.tsv       ortho_pairs.tsv of the copies (columns locusA, locusB by header name)
#   catalogue_pairs.tsv  the run's ortho/ortho_pairs.tsv (catalogue arrays in a flank pair; may be absent)
# Output: position copies_present members classes subfamilies nearest_arrays dist_bp nearest_array_in_array_pair
#   (members sorted; copies_present in genomes.tsv order; last column: nearest arrays of the `near` members that are
#   themselves in a catalogue flank pair, or -)
# Tools: gawk.
# =============================================================================
set -euo pipefail
[[ $# -eq 5 ]] || { echo "Usage: $0 <copies.tsv> <copy_pairs.tsv> <catalogue_pairs.tsv> <genomes.tsv> <out.tsv>" >&2; exit 1; }
CP=$1; PAIRS=$2; APAIRS=$3; GENOMES=$4; OUT=$5
export LC_ALL=C
[[ -f "$APAIRS" ]] || APAIRS=/dev/null
gawk -F'\t' -v OFS='\t' -v CP="$CP" -v AP="$APAIRS" -v GT="$GENOMES" '
  function f(x) { if (!(x in par)) par[x] = x; while (par[x] != x) { par[x] = par[par[x]]; x = par[x] } return x }
  function col(h, name,   i) { for (i = 1; i <= NF; i++) if ($i == name) return i; return 0 }
  BEGIN {
      while ((getline l < GT) > 0) { split(l, g, "\t"); if (g[1] != "" && g[1] !~ /^#/) codes[++nc] = g[1] }
      while ((getline l < CP) > 0) { n = split(l, a, "\t"); if (++k == 1) continue
          cls[a[1]] = a[n]; code[a[1]] = a[3]; subf[a[1]] = a[13]; dist[a[1]] = a[22]; near[a[1]] = a[23] }
      FS = "\t"
      while ((getline l < AP) > 0) { $0 = l; if (++ka == 1) { ia = col(0, "locusA"); ib = col(0, "locusB"); continue }
          inpair[$ia] = 1; inpair[$ib] = 1 }
  }
  FNR == 1 { ia = col(0, "locusA"); ib = col(0, "locusB"); next }
  { x = f($ia); y = f($ib); if (x != y) par[x] = y }
  END {
      for (x in par) { r = f(x); mem[r] = mem[r] SUBSEP x }
      m = 0
      for (r in mem) { n = split(substr(mem[r], 2), v, SUBSEP); asort(v); s = v[1]; for (i = 2; i <= n; i++) s = s "\001" v[i]
          key[++m] = s }
      asort(key)
      print "position", "copies_present", "members", "classes", "subfamilies", "nearest_arrays", "dist_bp", "nearest_array_in_array_pair"
      for (j = 1; j <= m; j++) {
          n = split(key[j], v, "\001"); cs = ""; ms = ""; cl = ""; sf = ""; na = ""; db = ""; ni = ""
          for (c = 1; c <= nc; c++) for (i = 1; i <= n; i++) if (code[v[i]] == codes[c]) { cs = cs (cs == "" ? "" : ",") codes[c]; break }
          for (i = 1; i <= n; i++) { p = (i > 1 ? "," : ""); ms = ms p v[i]; cl = cl p cls[v[i]]; sf = sf p subf[v[i]]
              na = na p near[v[i]]; db = db p dist[v[i]]
              if (cls[v[i]] == "near" && (near[v[i]] in inpair)) ni = ni (ni == "" ? "" : ",") near[v[i]] }
          print sprintf("P%02d", j), cs, ms, cl, sf, na, db, (ni == "" ? "-" : ni)
      }
  }' "$PAIRS" > "$OUT"
echo "positions: $(( $(wc -l < "$OUT") - 1 ))"
