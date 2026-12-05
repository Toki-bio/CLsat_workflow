# mg18_units_fasta.py: write the full 41-column units from mg18_units.py output as FASTA for one multiple alignment.
# Rows: the three consensus thirds, then every full unit of every satellite locus in input order.
# Name: <L|H>_<locus>_<assembly>_u<NN>_R<third>; L = TRF period 41 (low), H = TRF period 123 (high).
# A unit's sequence = its bases in column order with inserted bases put back after their column (gaps dropped).
# Usage: python mg18_units_fasta.py units.json out.fa
import json, sys

d = json.load(open(sys.argv[1], encoding="utf-8"))
T = 41
with open(sys.argv[2], "w", encoding="utf-8") as o:
    for k in range(3):
        o.write(f">R{k}_consensus_{k*T+1}-{(k+1)*T}\n{d['consensus'][k*T:(k+1)*T]}\n")
    for c in d["copies"]:
        tag = "H" if c["period"] == "123" else "L"
        n = 0
        for r in c["rows"]:
            if r["covered"] != T:
                continue
            n += 1
            s = ""
            for j, ch in enumerate(r["cells"]):
                if ch != "-":
                    s += ch
                s += r["ins"].get(str(j), "")
            o.write(f">{tag}_{c['id']}_{c['assembly']}_u{n:02d}_R{r['third']}\n{s}\n")
