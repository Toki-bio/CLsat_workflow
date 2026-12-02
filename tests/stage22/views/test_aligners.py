"""Oracle test: outside_views.py re-implementations of Biopython PairwiseAligner against Biopython itself
(global first path with free end gaps, as insertion_bounds.py; local score, as check_copies.py).
Random sequences with an insertion and tandem/low-complexity stretches (many equal-score paths), plus the real
traced pairs given on the command line (optional: a folder of traced/*.aln.fa)."""
import random, sys, os, glob
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..', '..', 'satpipe', 'stages', '08_outside'))
import outside_views as V
from Bio import Align
g = Align.PairwiseAligner(mode='global', match_score=2, mismatch_score=-3, open_gap_score=-6, extend_gap_score=-1, end_gap_score=0)
loc = Align.PairwiseAligner(); loc.mode = 'local'; loc.match_score = 2; loc.mismatch_score = -3; loc.open_gap_score = -5; loc.extend_gap_score = -2
rnd = random.Random(11)
def mut(s, r):
    return ''.join(rnd.choice('ACGT') if rnd.random() < r else c for c in s)
bad = n = 0
for it in range(400):
    alph = rnd.choice(['ACGT', 'AC', 'AAAT'])
    L = rnd.randint(1, 60)
    left = ''.join(rnd.choice(alph) for _ in range(L)); right = ''.join(rnd.choice(alph) for _ in range(rnd.randint(1, 60)))
    ins = ''.join(rnd.choice(alph) for _ in range(rnd.randint(0, 50)))
    q = left + ins + right
    t = mut(left, 0.1) + ''.join(rnd.choice(alph) for _ in range(rnd.randint(0, 5))) + mut(right, 0.1)
    if rnd.random() < 0.3: q, t = t, q
    a = g.align(q, t)[0]; ref = (a[0], a[1])
    mine = V.global_first_path(q, t)
    n += 1
    if ref != mine:
        bad += 1
        if bad < 4: print('GLOBAL DIFF', q, t, ref, mine, sep='\n')
    s1 = loc.score(q, t); s2 = V.local_score_gotoh(q, t)
    if abs(s1 - s2) > 1e-9:
        bad += 1; print('LOCAL DIFF', q, t, s1, s2)
print('random pairs', n, 'differences', bad)
if len(sys.argv) > 1:
    m = 0
    for fn in sorted(glob.glob(os.path.join(sys.argv[1], '*.aln.fa')))[:int(sys.argv[2]) if len(sys.argv) > 2 else None]:
        recs = V.read_fasta(fn)
        q = recs[0][1].replace('-', '').upper()
        for d, s in recs[1:2]:
            t = s.replace('-', '').upper()
            a = g.align(q, t)[0]
            ok = (a[0], a[1]) == V.global_first_path(q, t)
            m += 1; print(os.path.basename(fn), 'global', 'same' if ok else 'DIFF')
# the flank self-similarity calls of outside_views.self_similarity on the published aln/ (local_score(q, mono),
# local_score(c + c, mono)) against Biopython with the same scores
PUB = 'C:/work/CLsat-viewer/solos'
C = {V.rid(d): s.upper() for d, s in V.read_fasta(f'{PUB}/subsubfamily_consensuses_AAAGAAG.fasta')}
import csv as _csv
nb = nn = 0
for t in _csv.DictReader(open('C:/work/CLsat/review/results_revision/solos/tables/solo_copies_classified.tsv', encoding='utf-8'), delimiter='\t'):
    if t['class'] not in ('near', 'dispersed'): continue
    b = V.read_fasta(f"{PUB}/aln/{t['id']}.fa")[1][1].replace('-', '')
    up = [k for k, y in enumerate(b) if y.isupper()]
    cp = b[up[0]:up[-1] + 1].upper(); c = C[t['subfamily']]; m = len(c); s0 = max(0, len(cp) // 2 - m // 2); mono = cp[s0:s0 + m]
    for q in (b[:up[0]].upper(), b[up[-1] + 1:].upper(), c + c):
        if len(q) < 20: continue
        nn += 1
        if abs(loc.score(q, mono) - V.local_score_gotoh(q, mono)) > 1e-9: nb += 1
print('self-similarity local scores', nn, 'differences vs Biopython', nb)
