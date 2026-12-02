#!/usr/bin/env python3
"""Dinucleotide-preserving shuffle (Altschul & Erickson 1985, Euler-tour method) of each FASTA record.
Usage: dinuc_shuffle.py in.fa N_REPLICATES SEED > out.fa   (records named shuf<k>_<name>)
The shuffled monomer keeps the exact dinucleotide counts, first and last letter of the original."""
import sys, random, collections

def dishuffle(s, rng):
    if len(s) < 3:
        return s
    last = s[-1]
    while True:
        edges = collections.defaultdict(list)
        for a, b in zip(s, s[1:]):
            edges[a].append(b)
        # choose a last edge for every vertex except the final letter; must form a tree rooted at `last`
        lastedge = {}
        for v in edges:
            if v != last:
                lastedge[v] = rng.choice(edges[v])
        ok = True
        for v in lastedge:
            x, seen = v, set()
            while x != last:
                if x in seen or x not in lastedge:
                    ok = False; break
                seen.add(x); x = lastedge[x]
            if not ok:
                break
        if ok:
            break
    out = [s[0]]
    lists = {}
    for v, l in edges.items():
        l = list(l)
        if v in lastedge:
            l.remove(lastedge[v]); rng.shuffle(l); l.append(lastedge[v])
        else:
            rng.shuffle(l)
        lists[v] = l[::-1]
    cur = s[0]
    while lists.get(cur):
        cur = lists[cur].pop(); out.append(cur)
    t = ''.join(out)
    assert len(t) == len(s)
    assert collections.Counter(zip(t, t[1:])) == collections.Counter(zip(s, s[1:]))
    return t

recs = []; name = None
for l in open(sys.argv[1]):
    l = l.strip()
    if l.startswith('>'):
        name = l[1:].split()[0]; recs.append([name, ''])
    elif l:
        recs[-1][1] += l.upper()
rng = random.Random(int(sys.argv[3]))
for k in range(1, int(sys.argv[2]) + 1):
    for name, s in recs:
        print('>shuf%d_%s\n%s' % (k, name, dishuffle(s, rng)))
