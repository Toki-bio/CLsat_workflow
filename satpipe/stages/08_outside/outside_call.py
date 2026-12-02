#!/usr/bin/env python3
"""Stage 22 outside, step c2: family and sub-subfamily call of each copy for the viewer, from the stage's own rescoring.

The stage-20 candidate scan (candidate_scan.py) calls a family from windows inside the locus. With its default windows
of two monomers, a copy shorter than two monomers of a family gets no window of that family and scores 0 (Sval00049,
281 bp, CLsat3.2 at 206.6 bits, was called CLsat4 at 91 bits because only the 116-bp CLsat4 monomer gives a window that
fits); about a third of the copies are that short. Stage 22 runs the scan with one-monomer windows (--win-mono 1
--cover-end), but a window still scores only part of a copy. The rescoring of outside_copies.sh aligns the WHOLE copy against every sub-subfamily
consensus (ssearch36 -n -z 3, <copies_dir>/<code>.real.m8), so the call is taken from there; the scan is kept only for
its per-window tracks.

In <scan_dir>/candidates_summary.json, per copy present in the m8 files:
  bits      family -> best bits of its sub-subfamilies (0 when none aligned)
  call, call_bits, comp, comp_bits, delta     best family, second family (as candidate_scan.py, delta rounded to 0.1)
  subfamily, ss_bits, ss_pid, ss_second, ss_delta, ss_confident   best sub-subfamily of the called family, the second
            one of that family (as candidate_subsubfamily.py; confident = delta >= --confident-delta or no second)
Family of a sub-subfamily = its name before the first dot (outside_copies.sh rule).

Usage: outside_call.py <scan_dir> <copies_dir> <families.tsv> [--confident-delta 10] [--ids copy_ids.tsv]
  --ids  id <TAB> cluster (outside_classify.sh): the m8 files name the search clusters, the summary the copy ids
"""
import argparse
import glob
import json


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('scan'); ap.add_argument('copies'); ap.add_argument('families')
    ap.add_argument('--confident-delta', type=float, default=10.0)
    ap.add_argument('--ids', default='')
    a = ap.parse_args()
    fams = []
    with open(a.families, encoding='utf-8') as f:
        for line in f:
            p = line.rstrip('\n').split('\t')
            if p and p[0] and not p[0].startswith('#'):
                fams.append(p[0])
    cl2id = {}
    if a.ids:
        with open(a.ids, encoding='utf-8') as f:
            for line in f:
                p = line.rstrip('\n').split('\t')
                if len(p) >= 2 and p[0] != 'id':
                    cl2id[p[1]] = p[0]
    best = {}                                     # id -> sub-subfamily -> (bits, pid)
    for m8 in sorted(glob.glob(f'{a.copies}/*.real.m8')):
        with open(m8, encoding='utf-8') as f:
            for line in f:
                if not line.strip() or line.startswith('#'):
                    continue
                p = line.rstrip('\n').split('\t')
                b = float(p[11]); d = best.setdefault(cl2id.get(p[0], p[0]) if cl2id else p[0], {})
                if p[1] not in d or b > d[p[1]][0]:
                    d[p[1]] = (b, float(p[2]))
    path = f'{a.scan}/candidates_summary.json'
    with open(path, encoding='utf-8') as f:
        data = json.load(f)
    n = 0
    for cid, s in data['summary'].items():
        if cid not in best:
            continue
        subs = best[cid]
        permax = {fam: 0.0 for fam in fams}
        for name, (b, _) in subs.items():
            fam = name.split('.')[0]
            if b > permax.get(fam, 0.0):
                permax[fam] = b
        order = sorted(permax.items(), key=lambda kv: -kv[1])
        comp = order[1] if len(order) > 1 else (None, 0.0)
        s.update(bits=permax, call=order[0][0], call_bits=order[0][1], comp=comp[0], comp_bits=comp[1],
                 delta=round(order[0][1] - comp[1], 1))
        own = sorted(((nm, bp) for nm, bp in subs.items() if nm.split('.')[0] == order[0][0]), key=lambda kv: -kv[1][0])
        if own:
            top, (tb, tp) = own[0]
            second, sb = (own[1][0], own[1][1][0]) if len(own) > 1 else (None, 0.0)
            delta = round(tb - sb, 1)
            s.update(subfamily=top, ss_bits=tb, ss_pid=tp, ss_second=second, ss_delta=delta,
                     ss_confident=bool(delta >= a.confident_delta or second is None))
        n += 1
    with open(path, 'w', encoding='utf-8') as f:
        json.dump(data, f, indent=1)
    print(f'calls from the rescoring: {n} of {len(data["summary"])} copies')


if __name__ == '__main__':
    main()
