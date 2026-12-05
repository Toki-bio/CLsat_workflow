# mg18_units.py: cut MG18 copies into units in the consensus frame, with gaps.
# The MG18 consensus (123 bp) = three 41-bp thirds R0 (1-41), R1 (42-82), R2 (83-123). Each copy is aligned to a cyclic
# graph: inside a third, position j -> j+1; from the last position of ANY third to the first position of ANY third.
# A copy built from one repeated third (period 41) therefore follows R1 R1 R1..., a copy built from the whole 123-bp
# unit follows R0 R1 R2 R0... Indels are allowed (linear gap). Every row starts at position 1 of a third, so all rows
# share the consensus frame. Scores: match +2, mismatch -2, gap -3, jump between thirds 0.
# Usage: python mg18_units.py examples.fa out.json
import json, sys

MATCH, MIS, GAP = 2, -2, -3
NEG = -10 ** 9


def read_fa(p):
    recs, h = [], None
    with open(p, encoding="utf-8") as f:
        for line in f:
            line = line.rstrip("\r\n")
            if line.startswith(">"):
                h = line[1:]; recs.append([h, ""])
            elif h is not None:
                recs[-1][1] += line.strip().upper()
    return recs


def align(seq, cons):
    T = 41; K = 3; N = K * T
    c = [cons[k * T + j] for k in range(K) for j in range(T)]
    ends = [k * T + T - 1 for k in range(K)]
    def preds(n):
        return ends if n % T == 0 else [n - 1]
    L = len(seq)
    M = [[NEG] * N for _ in range(L)]; I = [[NEG] * N for _ in range(L)]; D = [[NEG] * N for _ in range(L)]
    pM = [[None] * N for _ in range(L)]; pI = [[None] * N for _ in range(L)]; pD = [[None] * N for _ in range(L)]
    for i in range(L):
        for n in range(N):
            s = MATCH if seq[i] == c[n] else MIS
            if i == 0:
                M[i][n] = s; pM[i][n] = ("start",)
            else:
                best, arg = NEG, None
                for q in preds(n):
                    for st, mat in (("M", M), ("I", I), ("D", D)):
                        v = mat[i - 1][q]
                        if v > best: best, arg = v, (st, i - 1, q)
                # a copy may also start here (its first bases are not satellite)
                M[i][n] = s + best; pM[i][n] = arg
                a, b = M[i - 1][n], I[i - 1][n]
                if a >= b: I[i][n] = a + GAP; pI[i][n] = ("M", i - 1, n)
                else: I[i][n] = b + GAP; pI[i][n] = ("I", i - 1, n)
        for _ in range(2):          # deletions; two passes because the graph is cyclic through the thirds' ends
            for n in range(N):
                for q in preds(n):
                    for st, mat in (("M", M), ("D", D)):
                        v = mat[i][q] + GAP
                        if v > D[i][n]: D[i][n] = v; pD[i][n] = (st, i, q)
    best, cur = NEG, None
    for n in range(N):
        for st, mat in (("M", M), ("I", I)):
            if mat[L - 1][n] > best: best, cur = mat[L - 1][n], (st, L - 1, n)
    ops = []
    while cur and cur[0] != "start":
        st, i, n = cur
        ops.append(cur)
        cur = {"M": pM, "I": pI, "D": pD}[st][i][n]
    ops.reverse()
    return ops, best


def rows_from(ops, seq, cons):
    T = 41
    rows, row = [], None
    for st, i, n in ops:
        k, j = divmod(n, T)
        if st in ("M", "D") and (row is None or j == 0):   # every row starts at position 1 of a third
            row = {"k": k, "cells": [None] * T, "ins": {}}
            rows.append(row)
        if st == "M": row["cells"][j] = seq[i]
        elif st == "D": row["cells"][j] = "-"
        else: row["ins"][j] = row["ins"].get(j, "") + seq[i]
    out = []
    for r in rows:
        ref = cons[r["k"] * T:(r["k"] + 1) * T]
        cov = [j for j in range(T) if r["cells"][j] is not None]
        m = sum(1 for j in cov if r["cells"][j] == ref[j])
        nins = sum(len(v) for v in r["ins"].values())
        out.append({"third": r["k"], "cells": "".join(x if x is not None else " " for x in r["cells"]),
                    "ins": {str(j): v for j, v in r["ins"].items()}, "covered": len(cov), "match": m,
                    "id": round(100 * m / (len(cov) + nins), 1) if cov else 0.0})
    return out


def main():
    recs = read_fa(sys.argv[1])
    cons = recs[0][1]; assert len(cons) == 123, len(cons)
    res = {"consensus": cons, "copies": []}
    for h, s in recs[1:]:
        ops, score = align(s, cons)
        rows = rows_from(ops, s, cons)
        # control: every base of the copy is used exactly once (row cells + insertions)
        used = sum(sum(1 for ch in r["cells"] if ch not in " -") + sum(len(v) for v in r["ins"].values()) for r in rows)
        assert used == len(s), (h, used, len(s))
        f = h.split()
        meta = dict(x.split("=") for x in f[4:])
        res["copies"].append({"id": f[0], "assembly": f[1], "region": f[2], "strand": f[3], "length": len(s),
                              "pid": meta.get("pid"), "period": meta.get("period"), "score": score, "rows": rows})
        print(f[0], meta.get("period"), "rows", len(rows), "thirds", "".join(str(r["third"]) for r in rows),
              "mean id full rows", round(sum(r["id"] for r in rows if r["covered"] == 41) / max(1, sum(1 for r in rows if r["covered"] == 41)), 1))
    with open(sys.argv[2], "w", encoding="utf-8") as o:
        json.dump(res, o)


main()
