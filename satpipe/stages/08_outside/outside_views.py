#!/usr/bin/env python3
"""Stage 22 outside, step g: alignment views of the copies outside the catalogued arrays.

Builds, in one run and directly in their final form, the views that the CLsat review published in
CLsat-viewer/solos/ (folder and file names kept, so the viewer links keep working):

  aln/<id>.fa        copy (300-bp flanks lowercase) vs its sub-subfamily consensus tiled in the copy's phase,
                     mafft --globalpair; consensus orientation (minus-strand copies reverse-complemented)
  aln/<id>.bed       BED marks on that alignment: left/right flank, monomers m01.. cut where the consensus position
                     returns to 1 (coverage n/L and identity), copy bases before the first consensus base, insertion
                     from empty sites (where the trace found any)
  flanks/<id>.fa     the two 600-bp flanks (header carries the stage-19 flank class)
  orth/<position>.fa members of each orthologous position with 600-bp flanks, mafft --localpair --maxiterate 1000
  traced/<id>.aln.fa cross-assembly alignment of the trace step, copy columns UPPERCASE (whole span between the first
                     and last source-copy column; for copies with an insertion from empty sites: that insertion),
                     turned to the consensus orientation, tiled consensus added as the last row (placed through
                     aln/<id>.fa, no realignment)
  traced/<id>.bed    the aln/ marks placed on the source row
  traced/flipped.txt copies whose cross-assembly alignment was reverse-complemented
  traced/status.tsv, traced/flanks_used.tsv   copied from the trace folder
  stacked/<id>.stacked.fa  monomers stacked in the consensus frame (near and dispersed copies), coverage/identity in
                     the row names, flank rows lowercase
  boundaries/insertion_bounds.tsv  insertion boundaries from the empty sites
  flank_self_similarity.tsv  middle monomer of each near/dispersed copy scored against the doubled consensus and
                     against each flank; flag 'flank repeats the copy' (used by copy_checks)
  copy_checks.tsv    per-copy checks (near and dispersed copies)
  views.tsv          id, consensus, tiles, core_bp, strand

Port of the one-off scripts of the CLsat revision (results in C:/work/CLsat-viewer/solos, git commits 3a1a6eb
2026-11-11 to 1c07de8 2026-12-02), in the order they were applied:
  C:/work/CLsat/review/results_revision/solos/scripts/build_views.py   (2026-11-11; aln/, flanks/, orth/, views.tsv)
  CLsat-viewer/solos/traced/mark_copy_columns.py                       (2026-11-18/19; copy columns uppercase)
  CLsat-viewer/solos/boundaries/insertion_bounds.py                    (2026-11-18; Biopython PairwiseAligner, global,
                                                                        match 2, mismatch -3, open -6, extend -1, free
                                                                        end gaps; re-implemented here with Biopython's
                                                                        first-path traceback)
  CLsat-viewer/solos/traced/add_consensus.py                           (2026-12-01/02; flip + consensus row)
  CLsat-viewer/solos/boundaries/make_beds.py                           (2026-11-18 .. 2026-12-02; BED marks, insertion
                                                                        case in traced/)
  CLsat-viewer/solos/stacked/make_stacked.py                           (2026-11-18 .. 2026-11-30)
  inline command of the review session, run in CLsat-viewer/solos     (2026-12-02; flank_self_similarity.tsv, Biopython
                                                                        local score re-implemented)
  C:/work/CLsat/review/results_revision/solos/scripts/check_copies.py  (2026-12-02; Biopython local score re-implemented)
The sub-subfamily consensuses are the run's anchored (stage-21, AAAGAAG frame) set; the one-off views used the same
sequences (Monsoon solos/views/cons.fa = CLsat-viewer/solos/subsubfamily_consensuses_AAAGAAG.fasta).

Usage:
  outside_views.py --copies copies.tsv --positions positions.tsv --trace <trace_dir> --genomes genomes.tsv
                   --subx <anchored sub-subfamily consensus fasta> --families families.tsv --out <views_dir>
                   [--ids ids.txt] [--flank-class flank_class.tsv]
Inputs:
  copies.tsv     outside_classify.sh output (id set copy contig start0 end len ... strand ... subfamily family ...
                 bits second second_bits ... class), columns by header name
  positions.tsv  outside_positions.sh output (position copies_present members ...)
  trace_dir      outside_trace.sh output: aln/<id>.aln.fa, status.tsv, flanks_used.tsv
  genomes.tsv    code<TAB>fasta (samtools-indexed)
  families.tsv   family mono consensus (consensus used only for a copy whose family has no sub-subfamily)
  ids.txt        optional: only these copies (first column); positions only when all members are selected
  flank_class    optional, default <dir of copies.tsv>/ortho/flank_class.tsv (locus side class); missing -> not_run
Tools: samtools, mafft (on PATH). Python 3 standard library only.
"""
import argparse, csv, math, os, re, shutil, subprocess, sys, tempfile
from collections import Counter

FL = 600; ALNFL = 300; SHOW = 300
PIECE = 9000     # copy-vs-tiled-consensus alignment in pieces of this size when mafft fails on the whole copy (piece +
                 # half a monomer stays <= 10 kb: mafft --globalpair, as every copy under 10 kb; 100-kb pieces of
                 # SFlat00443 failed the same way, t19)
COL = {'flank': '160,160,160', 'm1': '30,136,229', 'm2': '0,150,136', 'part': '255,179,0', 'ins': '211,47,47'}
T5 = str.maketrans('ACGTNacgtn', 'TGCANtgcan')          # build_views.py complement (aln/, orth/)
TIU = str.maketrans('ACGTUMRWSYKVHDBXNacgtumrwsykvhdbxn',  # Biopython reverse_complement (traced/), case kept
                    'TGCAAKYWSRMBDHVXNtgcaakywsrmbdhvxn')


def rc5(s): return s.translate(T5)[::-1]
def rciu(s): return s.translate(TIU)[::-1]


def wtext(path, text):
    with open(path, 'w', encoding='utf-8', newline='\n') as f: f.write(text)


def read_fasta(path):
    """[(description, sequence)] like Bio.SeqIO 'fasta': title line without '>', sequence lines joined, whitespace dropped"""
    recs = []
    with open(path, encoding='utf-8') as f:
        for l in f:
            if l.startswith('>'): recs.append([l[1:].rstrip(), []])
            elif recs: recs[-1][1].append(''.join(l.split()))
    return [(d, ''.join(s)) for d, s in recs]


def rid(desc): return desc.split()[0] if desc.split() else ''


def read_tsv(path):
    with open(path, encoding='utf-8') as f: return list(csv.DictReader(f, delimiter='\t'))


# ---------------------------------------------------------------- genome access and mafft (build_views.py)
class Genomes:
    def __init__(self, path):
        self.G = {}
        with open(path, encoding='utf-8') as f:
            for l in f:
                p = l.rstrip('\n').split('\t')
                if len(p) >= 2 and p[0] and not p[0].startswith('#'): self.G[p[0]] = p[1]
        self.clen = {}

    def ctg_len(self, sp, c):
        if (sp, c) not in self.clen:
            with open(self.G[sp] + '.fai', encoding='utf-8') as f:
                for l in f:
                    p = l.split('\t'); self.clen[(sp, p[0])] = int(p[1])
        return self.clen[(sp, c)]

    def fetch(self, sp, c, s, e):   # 0-based half-open, clipped
        s = max(0, s); e = min(self.ctg_len(sp, c), e)
        if e <= s: return ''
        out = subprocess.run(['samtools', 'faidx', self.G[sp], f'{c}:{s+1}-{e}'], capture_output=True, text=True,
                             check=True).stdout
        return ''.join(out.split('\n')[1:])


def mafft(recs, tmpdir, mode='localpair'):
    fd, tmp = tempfile.mkstemp(suffix='.in', dir=tmpdir)
    with os.fdopen(fd, 'w', encoding='utf-8', newline='\n') as f:
        for n, s in recs: f.write(f'>{n}\n{s}\n')
    big = max(len(s) for _, s in recs) > 10000
    args = ['mafft', '--auto'] if big else ['mafft', '--' + mode, '--maxiterate', '1000']
    try:
        return subprocess.run(args + ['--preservecase', '--quiet', tmp], capture_output=True, text=True, check=True).stdout
    finally:
        os.remove(tmp)


def readaln(txt):
    d = []
    for l in txt.splitlines():
        if l.startswith('>'): d.append([l[1:], ''])
        elif d: d[-1][1] += l.strip()
    return d


def phase(cons, core):
    """rotation of cons whose tiling shares the most 8-mers with the first 300 bp of core"""
    K = 8; head = core[:300].upper()
    words = {head[i:i+K] for i in range(len(head) - K + 1)}
    best, br = -1, 0
    for r in range(len(cons)):
        t = (cons[r:] + cons[:r]) * 3
        sc = sum(1 for i in range(len(head) - K + 1) if t[i:i+K] in words and t[i:i+K] == head[i:i+K])
        if sc > best: best, br = sc, r
    return cons[br:] + cons[:br]


def cons_name(r, CONS):
    """the copy's sub-subfamily; else the first sub-subfamily of its family (one-off FAM_DEFAULT), else the family"""
    if r['subfamily'] in CONS: return r['subfamily']
    for k in CONS:
        if k == r['family'] or k.startswith(r['family'] + '.'): return k
    return r['family']


# ---------------------------------------------------------------- Biopython PairwiseAligner re-implementations
NEG = float('-inf')


def global_first_path(A, B, match=2, mismatch=-3, gopen=-6, gext=-1):
    """Biopython PairwiseAligner(mode='global', match_score, mismatch_score, open_gap_score, extend_gap_score,
    end_gap_score=0).align(A, B)[0]: Gotoh with free end gaps, first path (traceback prefers M, then Ix, then Iy).
    Returns the two gapped rows."""
    nA, nB = len(A), len(B)
    eps = 1e-6
    M_row = [0.0] + [NEG] * nB
    Ix_row = [NEG] * (nB + 1)
    Iy_row = [0.0] + [0.0] * nB                     # left end gaps in A free (open 0, extend 0)
    Iy_row[0] = NEG
    trM = [[0] * (nB + 1) for _ in range(nA + 1)]
    trX = [[0] * (nB + 1) for _ in range(nA + 1)]
    trY = [[0] * (nB + 1) for _ in range(nA + 1)]
    for i in range(1, nA + 1): trX[i][0] = 2
    if nA >= 1: trX[1][0] = 1
    for j in range(1, nB + 1): trY[0][j] = 4
    if nB >= 1: trY[0][1] = 1

    def sel(s1, s2, s3):
        tr = 1; sc = s1
        if s2 > sc + eps: sc = s2; tr = 2
        elif s2 > sc - eps: tr |= 2
        if s3 > sc + eps: sc = s3; tr = 4
        elif s3 > sc - eps: tr |= 4
        return sc, tr

    for i in range(1, nA + 1):
        a = A[i - 1]; last_i = (i == nA)
        M_t, Ix_t, Iy_t = M_row[0], Ix_row[0], Iy_row[0]
        M_row[0] = NEG; Ix_row[0] = 0.0; Iy_row[0] = NEG        # left end gap in B free
        oA = 0.0 if last_i else gopen; eA = 0.0 if last_i else gext
        tM, tX, tY = trM[i], trX[i], trY[i]
        for j in range(1, nB + 1):
            last_j = (j == nB)
            sc, tr = sel(M_t, Ix_t, Iy_t); tM[j] = tr
            M_t = M_row[j]
            M_row[j] = sc + (match if a == B[j - 1] else mismatch)
            oB = 0.0 if last_j else gopen; eB = 0.0 if last_j else gext
            sc, tr = sel(M_t + oB, Ix_row[j] + eB, Iy_row[j] + oB); tX[j] = tr
            Ix_t = Ix_row[j]; Ix_row[j] = sc
            sc, tr = sel(M_row[j - 1] + oA, Ix_row[j - 1] + oA, Iy_row[j - 1] + eA); tY[j] = tr
            Iy_t = Iy_row[j]; Iy_row[j] = sc
    best = max(M_row[nB], Ix_row[nB], Iy_row[nB])
    if M_row[nB] >= best - eps: m = 1
    elif Ix_row[nB] >= best - eps: m = 2
    else: m = 4
    i, j = nA, nB; ra, rb = [], []
    if m == 1: trace = trM[i][j]; ra.append(A[i-1]); rb.append(B[j-1]); i -= 1; j -= 1
    elif m == 2: trace = trX[i][j]; ra.append(A[i-1]); rb.append('-'); i -= 1
    else: trace = trY[i][j]; ra.append('-'); rb.append(B[j-1]); j -= 1
    while True:
        if trace & 1:
            if i == 0 and j == 0: break
            trace = trM[i][j]
            ra.append(A[i-1]); rb.append(B[j-1]); i -= 1; j -= 1
        elif trace & 2:
            trace = trX[i][j]; ra.append(A[i-1]); rb.append('-'); i -= 1
        elif trace & 4:
            trace = trY[i][j]; ra.append('-'); rb.append(B[j-1]); j -= 1
        else: break
    return ''.join(reversed(ra)), ''.join(reversed(rb))


def local_score_gotoh(A, B, match=2, mismatch=-3, gopen=-5, gext=-2):
    """Smith-Waterman-Gotoh best local score (three states, scores floored at 0)"""
    nB = len(B); best = 0
    Mprev = [0] * (nB + 1); Xprev = [NEG] * (nB + 1); Yprev = [NEG] * (nB + 1)
    for i in range(1, len(A) + 1):
        a = A[i - 1]
        Mcur = [0] * (nB + 1); Xcur = [NEG] * (nB + 1); Ycur = [NEG] * (nB + 1)
        for j in range(1, nB + 1):
            m = max(Mprev[j - 1], Xprev[j - 1], Yprev[j - 1]) + (match if a == B[j - 1] else mismatch)
            if m < 0: m = 0
            Mcur[j] = m
            x = max(Mprev[j] + gopen, Xprev[j] + gext, Yprev[j] + gopen)
            Xcur[j] = x
            y = max(Mcur[j - 1] + gopen, Xcur[j - 1] + gopen, Ycur[j - 1] + gext)
            Ycur[j] = y
            if m > best: best = m
        Mprev, Xprev, Yprev = Mcur, Xcur, Ycur
    return float(best)


# ---------------------------------------------------------------- insertion boundaries (insertion_bounds.py)
MERGE = 30


def ins_blocks(q, t):
    s, tt = global_first_path(q, t)
    n = len(s)
    runs = []; k = 0
    while k < n:
        if tt[k] == '-' and s[k] != '-':
            j = k
            while j < n and tt[j] == '-': j += 1
            runs.append([k, j - 1]); k = j
        else: k += 1
    if not runs: return None, None, 0
    merged = [runs[0]]
    for r in runs[1:]:
        between = sum(1 for k in range(merged[-1][1] + 1, r[0]) if tt[k] != '-')
        if between <= MERGE: merged[-1][1] = r[1]
        else: merged.append(r)
    best = max(merged, key=lambda r: sum(1 for k in range(r[0], r[1] + 1) if s[k] != '-'))
    srcpos = [-1] * n; p = 0
    for k in range(n):
        if s[k] != '-': srcpos[k] = p; p += 1
    ins_s = next(srcpos[k] for k in range(best[0], n) if srcpos[k] >= 0)
    ins_e = next(srcpos[k] for k in range(best[1], -1, -1) if srcpos[k] >= 0)
    filler = sum(1 for k in range(best[0], best[1] + 1) if tt[k] != '-')
    return ins_s, ins_e, filler


# ---------------------------------------------------------------- monomers and BED marks (make_beds.py)
def monomers(recs, CONS):
    a, b = recs[0][1], recs[1][1]
    name = rid(recs[0][0]).replace('_consensus_tiled', ''); c = CONS[name]; L = len(c)
    off = (c + c).find(a.replace('-', '').upper()[:40])
    res_of_col = {}; r = 0
    for k, y in enumerate(b):
        if y != '-': res_of_col[k] = r; r += 1
    N = r
    tiles = []; j = 0; cur = None; p = None; seen = []; lead = []; same = []; comp = []
    for k, (x, y) in enumerate(zip(a, b)):
        if x == '-' and y.isupper() and cur is None: lead.append(res_of_col[k]); continue
        if x != '-':
            p = (off + j) % L; j += 1
            if cur is None or p == 0: cur = []; tiles.append(cur); seen.append(set()); same.append(0); comp.append(0)
            if y.isupper(): cur.append(res_of_col[k]); seen[-1].add(p); comp[-1] += 1; same[-1] += (x.upper() == y)
        elif y.isupper() and cur is not None: cur.append(res_of_col[k])
    core = [res_of_col[k] for k, y in enumerate(b) if y.isupper()]
    mons = [(min(t), max(t), len(s) / L, (100.0 * m / n) if n else 0) for t, s, m, n in zip(tiles, seen, same, comp) if t]
    return name, L, N, core[0], core[-1], mons, lead


def feats(i, recs, CONS, INS, strand_rc):
    name, L, N, c0, c1, mons, lead = monomers(recs, CONS)
    F = [('left flank', 0, c0 - 1, COL['flank']), ('right flank', c1 + 1, N - 1, COL['flank'])]
    if lead: F.append((f'start not aligned to {name} ({len(lead)} bp)', min(lead), max(lead), COL['part']))
    for k, (s, e, cov, ident) in enumerate(mons):
        col = COL['part'] if cov < 0.9 else (COL['m1'] if k % 2 == 0 else COL['m2'])
        F.append((f'm{k + 1:02d} {name} {round(cov * L)}/{L} {ident:.0f}%', s, e, col))
    if i in INS:
        s, e = INS[i]
        if strand_rc: s, e = N - 1 - e, N - 1 - s
        F.append(('insertion (empty sites)', s, e, COL['ins']))
    return F, N


def bed_text(F, col_of_res, title):
    out = [f'track name="{title}"\n']
    for nm, s, e, col in sorted(F, key=lambda x: x[1]):
        if e < s: continue
        cs, ce = col_of_res[s], col_of_res[e]
        out.append(f'alignment\t{cs}\t{ce + 1}\t{nm}\t0\t.\t{cs}\t{ce + 1}\t{col}\n')
    return ''.join(out)


# ---------------------------------------------------------------- stacked monomers (make_stacked.py)
def stack(recs, CONS):
    a, b = recs[0][1], recs[1][1]
    name = rid(recs[0][0]).replace('_consensus_tiled', ''); c = CONS[name]; L = len(c)
    t = a.replace('-', '').upper(); off = (c + c).find(t[:40]); assert off >= 0
    tiles = []; j = 0; p = None; cur = None; lead = []
    for x, y in zip(a, b):
        if x == '-' and y.isupper() and cur is None: lead.append(y); continue
        if x != '-':
            p = (off + j) % L; j += 1
            if cur is None or p == 0: cur = {'pos': {}, 'ins': {}}; tiles.append(cur)
            cur['pos'][p] = y.upper() if y.isupper() or y == '-' else '-'
        elif y.isupper() and cur is not None:
            cur['ins'].setdefault(p, []).append(y)
    width = {q: max((len(tl['ins'].get(q, [])) for tl in tiles), default=0) for q in range(L)}

    def row(tl):
        out = []
        for q in range(L):
            out.append(tl['pos'].get(q, '-')); ins = tl['ins'].get(q, []); out.append(''.join(ins) + '-' * (width[q] - len(ins)))
        return ''.join(out)
    cons = ''.join(c[q] + '-' * width[q] for q in range(L))
    core = [k for k, y in enumerate(b) if y.isupper()]
    fL = ''.join(y for y in b[:core[0]] if y != '-').lower(); fR = ''.join(y for y in b[core[-1] + 1:] if y != '-').lower()
    p0, pe = [((off + sum(1 for x in a[:k] if x != '-')) % L) for k in (core[0], core[-1])]

    def frow(d):
        return ''.join(d.get(q, '-') + '-' * width[q] for q in range(L))
    left = {}; j = 0
    for q_abs in range(p0 - 1 - len(lead), p0 - 1 - len(lead) - 2 * L, -1):
        if j >= len(fL): break
        left.setdefault(q_abs // L, {})[q_abs % L] = fL[-1 - j]; j += 1
    right = {}; j = 0
    for q_abs in range(pe + 1, pe + 1 + 2 * L):
        if j >= len(fR): break
        right.setdefault(q_abs // L, {})[q_abs % L] = fR[j]; j += 1
    lrows = [(f'left_flank_{-k}', frow(left[k])) for k in sorted(left)]
    rrows = [(f'right_flank_{k + 1}', frow(right[k])) for k in sorted(right)]

    def tag(tl):
        cov = [q for q, x in tl['pos'].items() if x != '-']
        same = sum(1 for q in cov if tl['pos'][q] == c[q])
        return f"{len(cov)}of{L}_{(100 * same / len(cov)) if cov else 0:.0f}pct"
    lead_rows = []
    if lead:
        d = {}
        for j2, ch in enumerate(reversed(lead)): d[(p0 - 1 - j2) % L] = ch
        lead_rows = [(f'm00_start_not_aligned_{len(lead)}bp', frow(d))]
    rows = [(f'{name}_consensus', cons)] + lrows + lead_rows + [(f'm{k + 1:02d}_' + tag(tl), row(tl)) for k, tl in enumerate(tiles)] + rrows
    rows = [(n, s) for n, s in rows if n.endswith('consensus') or s.strip('-')]
    return name, rows, rid(recs[1][0])


# ---------------------------------------------------------------- cross-assembly alignment (mark_copy_columns.py, add_consensus.py)
def mark_copy_columns(recs, copy_len, show):
    src = recs[0][1]; k = 0; copycols = set()
    for c, ch in enumerate(src):
        if ch == '-': continue
        if show <= k < show + copy_len: copycols.add(c)
        k += 1
    lo, hi = min(copycols), max(copycols)
    return [(d, ''.join(ch.upper() if lo <= c <= hi else ch.lower() for c, ch in enumerate(s))) for d, s in recs]


def add_consensus(recs, pw):
    """returns (recs with consensus row last, flipped) or (None, None) when the source differs from aln/<id>.fa"""
    keep = [c for c in range(len(recs[0][1])) if any(s[c] != '-' for _, s in recs)]
    recs = [(d, ''.join(s[c] for c in keep)) for d, s in recs]
    a, b = pw[0][1], pw[1][1]
    src = recs[0][1]; flipped = False
    if b.replace('-', '').upper() != src.replace('-', '').upper():
        recs = [(d, rciu(s)) for d, s in recs]; src = recs[0][1]; flipped = True
    if b.replace('-', '').upper() != src.replace('-', '').upper(): return None, None
    face, before, pend = [], [], []
    for x, y in zip(a, b):
        if y == '-':
            if x != '-': pend.append(x)
            continue
        before.append(pend); pend = []; face.append(x)
    tail = pend
    rows = [[] for _ in recs]; cons = []; r = 0
    for c in range(len(src)):
        if src[c] != '-':
            for x in before[r]:
                cons.append(x)
                for row in rows: row.append('-')
            cons.append(face[r]); r += 1
        else:
            cons.append('-')
        for row, (_, s) in zip(rows, recs): row.append(s[c])
    for x in tail:
        cons.append(x)
        for row in rows: row.append('-')
    out = [(d, ''.join(row)) for (d, _), row in zip(recs, rows)] + [(rid(pw[0][0]), ''.join(cons).upper())]
    return out, flipped


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--copies', required=True); ap.add_argument('--positions', required=True)
    ap.add_argument('--trace', required=True); ap.add_argument('--genomes', required=True)
    ap.add_argument('--subx', required=True); ap.add_argument('--families', required=True)
    ap.add_argument('--out', required=True); ap.add_argument('--ids')
    ap.add_argument('--flank-class')
    A = ap.parse_args()
    for t in ('samtools', 'mafft'):
        if not shutil.which(t): sys.exit(f'outside_views: {t} not in PATH')
    CP = read_tsv(A.copies)
    if A.ids:
        with open(A.ids, encoding='utf-8') as f: want = {l.split('\t')[0].strip() for l in f if l.strip()}
        CP = [r for r in CP if r['id'] in want]
    sel = {r['id'] for r in CP}
    POS = [p for p in read_tsv(A.positions) if all(m in sel for m in p['members'].split(','))]
    G = Genomes(A.genomes)
    CONS = {}
    for d, s in read_fasta(A.subx): CONS[rid(d)] = s.upper().replace('-', '')
    with open(A.families, encoding='utf-8') as f:     # family mono consensus (sequence or FASTA path), no header
        for l in f:
            p = l.rstrip('\n').split('\t')
            if len(p) < 3 or not p[0] or p[0].startswith('#'): continue
            if p[0] in CONS or any(k.startswith(p[0] + '.') for k in CONS): continue
            CONS[p[0]] = (read_fasta(p[2])[0][1] if os.path.exists(p[2]) else p[2]).upper()   # family without sub-subfamilies
    fcp = A.flank_class or os.path.join(os.path.dirname(os.path.abspath(A.copies)), 'ortho', 'flank_class.tsv')
    FC = {}
    if os.path.exists(fcp):
        for r in read_tsv(fcp): FC.setdefault(r['locus'], {})[r['side']] = r['class']
    else:
        print(f'outside_views: no flank class table ({fcp}); flank headers say not_run', file=sys.stderr)
    O = A.out
    for d in ('aln', 'flanks', 'orth', 'traced', 'stacked', 'boundaries'): os.makedirs(os.path.join(O, d), exist_ok=True)
    tmpdir = tempfile.mkdtemp(prefix='outside_views.', dir=O)
    try:
        # 1. copy vs tiled consensus, flanks (build_views.py)
        ALN = {}; rows = []
        for r in CP:
            sp, c, s, e = r['copy'], r['contig'], int(r['start0']), int(r['end'])
            strand = r['strand'] if r['strand'] in ('+', '-') else '+'
            core = G.fetch(sp, c, s, e).upper()
            lf = G.fetch(sp, c, s - ALNFL, s).lower(); rf = G.fetch(sp, c, e, e + ALNFL).lower()
            sub = cons_name(r, CONS)
            cons = CONS[sub]; corev = rc5(core) if strand == '-' else core
            lfv, rfv = (rc5(rf), rc5(lf)) if strand == '-' else (lf, rf)
            pc = phase(cons, corev); n = max(1, math.ceil(len(corev) / len(pc)))
            try:
                a = readaln(mafft([('c', (pc * (n + 1))[:len(corev) + len(pc) // 2]), ('s', corev)], tmpdir, 'globalpair'))
                ca, sa = a[0][1], a[1][1]
            except subprocess.CalledProcessError as x:
                # mafft can stop on a long tandem array ("TOO MANY SEGMENTS": molly SFlat00443, 725 kb, 2026-12-04);
                # then align the copy in PIECE-bp pieces, each against its own tiled consensus, and join the pieces
                print(f"outside_views: {r['id']} ({len(corev)} bp): mafft exit {x.returncode}, aligned in "
                      f"{math.ceil(len(corev) / PIECE)} pieces of {PIECE} bp", file=sys.stderr)
                ca, sa = '', ''
                for k in range(0, len(corev), PIECE):
                    q = corev[k:k + PIECE]; pq = phase(cons, q); m = max(1, math.ceil(len(q) / len(pq)))
                    a = readaln(mafft([('c', (pq * (m + 1))[:len(q) + len(pq) // 2]), ('s', q)], tmpdir, 'globalpair'))
                    ca += a[0][1]; sa += a[1][1]
            recs = [(f"{sub}_consensus_tiled", f"{'-' * len(lfv)}{ca}{'-' * len(rfv)}"),
                    (f"{r['id']}|{sp}|{c}:{s+1}-{e}|{strand}|flanks_lowercase", f"{lfv}{sa}{rfv}")]
            wtext(os.path.join(O, 'aln', f"{r['id']}.fa"), ''.join(f'>{d}\n{q}\n' for d, q in recs))
            ALN[r['id']] = recs
            L = G.fetch(sp, c, s - FL, s); R = G.fetch(sp, c, e, e + FL)
            fl, fr = FC.get(r['id'], {}).get('L', 'not_run'), FC.get(r['id'], {}).get('R', 'not_run')
            wtext(os.path.join(O, 'flanks', f"{r['id']}.fa"),
                  f">{r['id']}|L|{c}:{max(0, s-FL)+1}-{s}|{fl}\n{L}\n>{r['id']}|R|{c}:{e+1}-{min(G.ctg_len(sp, c), e+FL)}|{fr}\n{R}\n")
            rows.append((r['id'], sub, n, len(core), strand))
        byid = {r['id']: r for r in CP}
        for p in POS:
            recs = []
            for m in p['members'].split(','):
                r = byid[m]; sp, c, s, e = r['copy'], r['contig'], int(r['start0']), int(r['end'])
                seq = G.fetch(sp, c, s - FL, s).lower() + G.fetch(sp, c, s, e).upper() + G.fetch(sp, c, e, e + FL).lower()
                if r['strand'] == '-': seq = rc5(seq)
                recs.append((f"{m}|{sp}|{c}:{s+1}-{e}|{r['strand']}", seq))
            wtext(os.path.join(O, 'orth', f"{p['position']}.fa"), mafft(recs, tmpdir))
        wtext(os.path.join(O, 'views.tsv'), 'id\tconsensus\ttiles\tcore_bp\tstrand\n' + ''.join('\t'.join(map(str, x)) + '\n' for x in rows))

        nTR, nFL, nINS, nCK = views_from_aln(O, CP, ALN, CONS, A.trace)
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)
    print(f'outside_views: {len(CP)} copies, {len(POS)} positions, {nTR} cross-assembly views '
          f'({nFL} flipped), {nINS} insertion-corrected, {nCK} checked copies')


def views_from_aln(O, CP, ALN, CONS, trace_dir):
    """steps after the copy-vs-consensus alignments: cross-assembly views, insertion bounds, BED marks, stacked
    monomers, flank self-similarity, copy checks. ALN: id -> [(description, gapped row)] of aln/<id>.fa"""
    byid = {r['id']: r for r in CP}; sel = set(byid)
    for d in ('aln', 'traced', 'stacked', 'boundaries'): os.makedirs(os.path.join(O, d), exist_ok=True)
    # 2. cross-assembly alignments: copy columns, insertion bounds, orientation, consensus row
    ST = {}
    stp = os.path.join(trace_dir, 'status.tsv')
    if os.path.exists(stp):
        with open(stp, encoding='utf-8') as f:
            for l in f:
                p = l.rstrip('\n').split('\t')
                if len(p) >= 8: ST[(p[0], p[4])] = p[7]
    TR = {}; SHOWN = {}
    for i in sorted(sel):
        fn = os.path.join(trace_dir, 'aln', f'{i}.aln.fa')
        if not os.path.exists(fn): continue
        recs = read_fasta(fn)
        m = re.search(r':(\d+)-\d+$', recs[0][0].split('|')[2])
        show = int(byid[i]['start0']) + 1 - int(m.group(1))       # source flank shown (SHOW unless the contig starts closer)
        if show != SHOW: print(f'outside_views: {i} left flank of the trace source is {show} bp', file=sys.stderr)
        TR[i] = mark_copy_columns(recs, int(byid[i]['end']) - int(byid[i]['start0']), show); SHOWN[i] = show
    bounds = ['id\ttarget\tstatus\tcatalog_start\tcatalog_end\tinsertion_start\tinsertion_end\tshift_start\tshift_end\tempty_site_filler_bp\n']
    INSL = {}
    for i in sorted(TR):
        seqs = {d.split('|')[1]: s.replace('-', '') for d, s in TR[i]}
        src = TR[i][0][0].split('|')[1]; q = seqs[src]
        ln = int(byid[i]['end']) - int(byid[i]['start0'])
        for t, seq in seqs.items():
            if t == src or ST.get((i, t)) != 'empty': continue
            s0, s1, tb = ins_blocks(q.upper(), seq.upper())
            c0, c1 = SHOWN[i], SHOWN[i] + ln - 1                  # the source flank shown (shorter at a contig start)
            bounds.append(f'{i}\t{t}\t{ST[(i, t)]}\t{c0}\t{c1}\t{s0}\t{s1}\t{s0 - c0}\t{s1 - c1}\t{tb}\n')
            INSL.setdefault(i, []).append((s0, s1))
    wtext(os.path.join(O, 'boundaries', 'insertion_bounds.tsv'), ''.join(bounds))
    INS = {k: Counter(v).most_common(1)[0][0] for k, v in INSL.items()}
    FLIP = []
    for i in sorted(TR):
        out, fl = add_consensus(TR[i], ALN[i])
        if out is None:
            print(f'outside_views: {i} trace source differs from aln/{i}.fa; no cross-assembly view', file=sys.stderr)
            del TR[i]; INS.pop(i, None); continue    # its insertion was measured on the trace source, not on aln/<id>.fa
        TR[i] = out
        if fl: FLIP.append(i)
    wtext(os.path.join(O, 'traced', 'flipped.txt'), ''.join(x + '\n' for x in FLIP))
    for x in ('status.tsv', 'flanks_used.tsv'):
        if os.path.exists(os.path.join(trace_dir, x)): shutil.copyfile(os.path.join(trace_dir, x), os.path.join(O, 'traced', x))

    # 3. BED marks (make_beds.py); insertion case in the cross-assembly alignments
    FLIPS = set(FLIP)
    for r in CP:
        i = r['id']; b = ALN[i][1][1]
        col_of_res = [k for k, y in enumerate(b) if y != '-']
        minus = i in FLIPS
        F, N = feats(i, ALN[i], CONS, INS, minus)
        wtext(os.path.join(O, 'aln', f'{i}.bed'), bed_text(F, col_of_res, f'{i} monomers'))
        if i not in TR: continue
        recs = TR[i]; src = recs[0][1]
        tcol = [k for k, y in enumerate(src) if y != '-']
        ins = INS.get(i)
        if ins and minus: ins = (N - 1 - ins[1], N - 1 - ins[0])
        Gf = []
        for nm, s, e, col in F:
            if ins:
                if nm in ('left flank', 'right flank'): continue
                s, e = max(s, ins[0]), min(e, ins[1])
                if e < s: continue
            Gf.append((nm, s, e, col))
        if ins:
            Gf += [('left flank', 0, ins[0] - 1, COL['flank']), ('right flank', ins[1] + 1, len(tcol) - 1, COL['flank'])]
        wtext(os.path.join(O, 'traced', f'{i}.bed'), bed_text(Gf, tcol, f'{i} monomers'))
        if ins:
            lo, hi = tcol[ins[0]], tcol[ins[1]]
            recs = [(d, s if rid(d).endswith('_consensus_tiled') else
                     ''.join(ch.upper() if lo <= k <= hi else ch.lower() for k, ch in enumerate(s))) for d, s in recs]
        wtext(os.path.join(O, 'traced', f'{i}.aln.fa'), ''.join(f'>{d}\n{s}\n' for d, s in recs))

    # 4. flank self-similarity, stacked monomers and copy checks of the near and dispersed copies
    SELF = {}; srows_out = ['id\tclass\tsubfamily\tcopy_bp\tscore_vs_consensus\tscore_vs_left_flank\tscore_vs_right_flank\tflag\n']
    for r in CP:
        if r['class'] not in ('near', 'dispersed'): continue
        row = self_similarity(r, ALN[r['id']], CONS)
        SELF[r['id']] = row[-1]
        srows_out.append('\t'.join(map(str, row)) + '\n')
    wtext(os.path.join(O, 'flank_self_similarity.tsv'), ''.join(srows_out))
    checks = []
    for r in CP:
        if r['class'] not in ('near', 'dispersed'): continue
        i = r['id']
        name, srows, hdr = stack(ALN[i], CONS)
        wtext(os.path.join(O, 'stacked', f'{i}.stacked.fa'),
              ''.join(f'>{n}{"" if n.endswith("consensus") else "|" + hdr.split("|")[1]}\n{s}\n' for n, s in srows))
        checks.append(copy_check(r, ALN[i], os.path.join(O, 'aln', f'{i}.bed'), CONS, SELF))
    with open(os.path.join(O, 'copy_checks.tsv'), 'w', encoding='utf-8', newline='') as f:
        fields = ['id', 'cls', 'sub', 'copy_bp', 'cover', 'gap_max', 'mono', 'low_mono', 'id_min', 'id_max',
                  'flank_cl_left', 'flank_cl_right', 'near_tie', 'flags']
        w = csv.DictWriter(f, fieldnames=fields, delimiter='\t')   # csv default CRLF line ends, as check_copies.py
        w.writeheader(); w.writerows(checks)
    return len(TR), len(FLIP), len(INS), len(checks)


def self_similarity(t, recs, CONS):
    """does a flank repeat the copy? The middle consensus-length stretch of the copy scored (local, match 2,
    mismatch -3, open -5, extend -2) against the doubled consensus and against each flank (inline code of the CLsat
    review, CLsat-viewer/solos, 2026-12-02). Row: id class subfamily copy_bp score_vs_consensus score_vs_left_flank
    score_vs_right_flank flag"""
    b = recs[1][1].replace('-', '')
    up = [k for k, y in enumerate(b) if y.isupper()]
    copy = b[up[0]:up[-1] + 1].upper(); L = b[:up[0]].upper(); Rr = b[up[-1] + 1:].upper()
    c = CONS[cons_name(t, CONS)]; m = len(c)
    s0 = max(0, len(copy) // 2 - m // 2); mono = copy[s0:s0 + m]
    def sc(q): return local_score_gotoh(q, mono) if len(q) >= 20 else 0
    sL, sR, sC = sc(L), sc(Rr), local_score_gotoh(c + c, mono)
    flag = 'flank repeats the copy' if max(sL, sR) >= sC else ''
    return [t['id'], t['class'], t['subfamily'], len(copy), round(sC), round(sL), round(sR), flag]


def copy_check(t, recs, bedfile, CONS, SELF):
    """check_copies.py, one copy"""
    i = t['id']; a, b = recs[0][1], recs[1][1]
    upcols = [k for k, y in enumerate(b) if y.isupper()]
    run = best = 0
    for k in range(upcols[0], upcols[-1] + 1):
        if b[k] != '-' and a[k] == '-': run += 1; best = max(best, run)
        elif b[k] != '-': run = 0
    with open(bedfile, encoding='utf-8') as f:
        bed = [l.rstrip('\n').split('\t') for l in f if l.startswith('alignment')]
    mons = [x for x in bed if re.match(r'm\d+ ', x[3])]
    covered = set()
    for x in mons: covered |= set(range(int(x[1]), int(x[2])))
    cover = sum(1 for k in upcols if k in covered) / len(upcols)
    full = [x for x in mons if (lambda g: int(g.group(1)) >= 0.9 * int(g.group(2)))(re.search(r' (\d+)/(\d+) ', x[3]))]
    ids = [int(re.search(r'(\d+)%$', x[3]).group(1)) for x in full]
    low = sum(1 for p in ids if p < 70)
    raw = b.replace('-', ''); u = [k for k, y in enumerate(raw) if y.isupper()]
    fl, fr = raw[:u[0]].upper(), raw[u[-1] + 1:].upper()
    c2 = CONS[cons_name(t, CONS)] * 2
    sl = local_score_gotoh(c2, fl) if len(fl) >= 20 else 0; sr = local_score_gotoh(c2, fr) if len(fr) >= 20 else 0
    second = t['second_bits'] not in ('', 'NA') and float(t['second_bits']) >= 0.95 * float(t['bits'])
    flags = []
    if cover < 0.8: flags.append(f'monomers cover {cover:.0%} of the copy')
    if best >= 30: flags.append(f'{best} bp of the copy not aligned to the consensus')
    if ids and low: flags.append(f'{low} of {len(ids)} full monomers below 70%')
    if max(sl, sr) >= 80: flags.append(f'CLsat continues into the {"left" if sl >= sr else "right"} flank (score {max(sl, sr):.0f})')
    if SELF.get(i): flags.append('flank repeats the copy')
    if min(len(fl), len(fr)) < 300: flags.append(f'flank cut by contig end ({min(len(fl), len(fr))} bp)')
    return dict(id=i, cls=t['class'], sub=t['subfamily'], copy_bp=len(u), cover=f'{cover:.2f}', gap_max=best,
                mono=len(ids), low_mono=low, id_min=min(ids) if ids else '', id_max=max(ids) if ids else '',
                flank_cl_left=round(sl), flank_cl_right=round(sr), near_tie=(t['second'] if second else ''), flags='; '.join(flags))


if __name__ == '__main__':
    main()
