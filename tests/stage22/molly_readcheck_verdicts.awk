# readcheck_verdicts.awk: verdict per copy from summary_h.tsv of molly_empty_readcheck.sh (satpipe tests/stage22).
# Usage: gawk -F'\t' -v OFS='\t' -f readcheck_verdicts.awk summary_h.tsv > verdicts.tsv
# Per fish (lat reads -> lat assembly; mex -> mex; formosa -> Flat and Fmex):
#   assembly lengths of that fish within tolerance (2 %, at least 10 bp) of each other form one class;
#   a read fits a class when within tolerance of it; a class is supported when >= 2 reads fit it;
#   reads fitting no class: "second length" when >= 2 of them agree (lat/mex are diploid: an allele the primary
#   assembly does not show; formosa: an allele not in Flat/Fmex).
# Per copy: "assemblies confirmed" = every fish with an assembly length and reads supports all its classes;
#   "ASSEMBLY NOT IN READS" = some class has < 2 fitting reads although the fish has reads; fish without reads listed.
# Family bp per assembly: 0 = no family sequence between the windows (copy absent there), > 0 = array present.
function tol(x) { return (x * 0.02 > 10) ? x * 0.02 : 10 }
function absd(x) { return x < 0 ? -x : x }
NR == 1 { next }
{
  kind = $1; id = $2; src = $3; fam = $4
  A["lat"] = $5; A["mex"] = $7; A["Flat"] = $9; A["Fmex"] = $11
  FB["lat"] = $6; FB["mex"] = $8; FB["Flat"] = $10; FB["Fmex"] = $12
  for (a in A) sub(/\*/, "", A[a])
  R["lat"] = $13; R["mex"] = $14; R["formosa"] = $15
  bad = 0; noreads = ""; text = ""; second = ""
  split("lat mex formosa", FI, " ")
  for (f = 1; f <= 3; f++) {
    fish = FI[f]; nc = 0; delete C; delete NM
    if (fish == "formosa") { split("Flat Fmex", AS, " "); na = 2 } else { AS[1] = fish; na = 1 }
    for (j = 1; j <= na; j++) { x = A[AS[j]]; if (x == "NA") continue
      hit = 0; for (c = 1; c <= nc; c++) if (absd(x - C[c]) <= tol(C[c])) { NM[c] = NM[c] "=" AS[j]; hit = 1 }
      if (!hit) { C[++nc] = x; NM[nc] = AS[j] } }
    n = (R[fish] == "") ? 0 : split(R[fish], v, ",")
    if (nc == 0) { text = text " " fish ":no_assembly_length(" n " reads)"; continue }
    if (n == 0) { noreads = noreads " " fish; text = text " " fish ":no_reads"; continue }
    delete S; no = 0; delete O
    for (i = 1; i <= n; i++) { fit = 0
      for (c = 1; c <= nc; c++) if (absd(v[i] - C[c]) <= tol(C[c])) { S[c]++; fit = 1 }
      if (!fit) O[++no] = v[i] }
    s = ""; for (c = 1; c <= nc; c++) { s = s (c > 1 ? " " : "") NM[c] "=" C[c] ":" (S[c] + 0); if (S[c] < 2) bad = 1 }
    # largest group of non-fitting reads that agree with each other
    best = 0; bv = ""; for (i = 1; i <= no; i++) { k = 0; for (j = 1; j <= no; j++) if (absd(O[j] - O[i]) <= tol(O[i])) k++; if (k > best) { best = k; bv = O[i] } }
    t = fish ":" n "reads[" s "]"; if (no) t = t "+other" no; if (best >= 2) { t = t "(second_length~" bv ":" best ")"; second = second " " fish }
    text = text " " t
  }
  fb = ""; for (j = 1; j <= 4; j++) { split("lat mex Flat Fmex", AL, " "); a = AL[j]; if (A[a] != "NA") fb = fb (fb == "" ? "" : " ") a "=" FB[a] }
  verdict = bad ? "ASSEMBLY NOT IN READS" : "assemblies confirmed"
  print kind, id, src, fam, verdict, (noreads == "" ? "-" : "no reads:" noreads), (second == "" ? "-" : "second length:" second), fb, text
}
