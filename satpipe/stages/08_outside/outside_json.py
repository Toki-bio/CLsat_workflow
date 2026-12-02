#!/usr/bin/env python3
"""Stage 22 outside, step h: the viewer products outside.json and strand.json from the stage tables.

outside.json  {"copies": {id: {...}}, "positions": {P..: {...}}, "threshold": {key: value of threshold.tsv}}
  per copy: code contig start (0-based) end class family subfamily bits n_mono strand nearest_locus dist_locus position,
  trace {target: {status gap clsat_bp hitL hitR}} (outside_trace.sh status.tsv), reads {animal: [{read allele_bp clsat_bp
  assembly}]} (outside_readcheck.sh reads.tsv), checks (views/copy_checks.tsv row, when present), views {name: path}
  (files of views/ that exist for the copy, paths relative to the outside folder; same names as CLsat-viewer/solos).
strand.json   {interval_id: {code, runs, junctions: [{pos, left, right, crossing_reads, reads_touching, status}]}}
  runs = "<n><strand><:families>" per run (outside_strand.sh runs.tsv); junction status from the read check
  (outside_junction_reads.sh crossing.tsv, point <id>_j<k> = k-th junction of the interval in junctions.tsv order):
  read-supported (>= MIN_CROSS crossing reads), possible assembly join (no crossing read, >= MIN_CROSS reads touching
  the window), too few reads (otherwise), no read check (no reads given for that genome).
Python: JSON assembly from several tables (no numerics). Missing optional tables are skipped.

Usage: outside_json.py <outside_dir> [--min-cross 3]
"""
import argparse
import csv
import json
import os


def rows(path, header=True, names=None):
    if not os.path.isfile(path):
        return []
    with open(path, encoding='utf-8', newline='') as f:
        if header:
            return list(csv.DictReader(f, delimiter='\t'))
        return [dict(zip(names, l.rstrip('\n').split('\t'))) for l in f if l.strip()]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('outside'); ap.add_argument('--min-cross', type=int, default=3)
    a = ap.parse_args(); D = a.outside
    copies = rows(f'{D}/copies.tsv')
    pos_of = {}
    positions = {}
    for p in rows(f'{D}/positions.tsv'):
        positions[p['position']] = {k: p[k] for k in p if k != 'position'}
        if os.path.isfile(f"{D}/views/orth/{p['position']}.fa"):
            positions[p['position']]['view'] = f"views/orth/{p['position']}.fa"
        for m in p['members'].split(','):
            pos_of[m] = p['position']
    trace = {}
    for r in rows(f'{D}/trace/status.tsv', False,
                  ['id', 'code', 'subfamily', 'len', 'target', 'hitL', 'hitR', 'status', 'gap', 'clsat_bp']):
        trace.setdefault(r['id'], {})[r['target']] = {k: r[k] for k in ('status', 'gap', 'clsat_bp', 'hitL', 'hitR')}
    reads = {}
    for r in rows(f'{D}/readcheck/reads.tsv'):
        reads.setdefault(r['id'], {}).setdefault(r['animal'], []).append(
            {'read': r['read'], 'allele_bp': r['allele_bp'], 'clsat_bp': r['CLsat_bp'], 'assembly': r['best_assembly']})
    checks = {r['id']: r for r in rows(f'{D}/views/copy_checks.tsv')}
    out = {}
    for c in copies:
        i = c['id']
        e = {'code': c['copy'], 'contig': c['contig'], 'start': int(c['start0']), 'end': int(c['end']), 'class': c['class'],
             'family': c['family'], 'subfamily': c['subfamily'], 'bits': c['bits'], 'n_mono': c['n_mono'], 'strand': c['strand'],
             'nearest_locus': c['nearest_locus'], 'dist_locus': c['dist_locus'], 'position': pos_of.get(i, '')}
        if i in trace:
            e['trace'] = trace[i]
        if i in reads:
            e['reads'] = reads[i]
        if i in checks:
            e['checks'] = {k: v for k, v in checks[i].items() if k != 'id'}
        v = {}
        for name, rel in (('aln', f'views/aln/{i}.fa'), ('aln_bed', f'views/aln/{i}.bed'),
                          ('stacked', f'views/stacked/{i}.stacked.fa'), ('traced', f'views/traced/{i}.aln.fa'),
                          ('traced_bed', f'views/traced/{i}.bed'), ('flanks', f'views/flanks/{i}.fa')):
            if os.path.isfile(f'{D}/{rel}'):
                v[name] = rel
        if v:
            e['views'] = v
        out[i] = e
    with open(f'{D}/outside.json', 'w', encoding='utf-8', newline='\n') as f:
        th = {r['key']: r['value'] for r in rows(f'{D}/threshold.tsv')}
        json.dump({'copies': out, 'positions': positions, 'threshold': th}, f, indent=1, sort_keys=False)
        f.write('\n')
    # strand
    checked = {r['code'] for r in rows(f'{D}/reads.tsv', False, ['code', 'file'])}
    cross = {r['point']: r for r in rows(f'{D}/junction_reads/crossing.tsv')}
    st = {}
    for r in rows(f'{D}/strand/runs.tsv', False, ['id', 'code', 'n_runs', 'n_junctions', 'runs']):
        st[r['id']] = {'code': r['code'], 'runs': r['runs'], 'junctions': []}
    k = {}
    for j in rows(f'{D}/strand/junctions.tsv', False, ['id', 'code', 'contig', 'pos', 'left', 'right']):
        k[j['id']] = k.get(j['id'], 0) + 1
        x = cross.get(f"{j['id']}_j{k[j['id']]}")
        if j['code'] not in checked or x is None:
            n_c, n_t, s = None, None, 'no read check'
        else:
            n_c, n_t = int(x['crossing_reads']), int(x['reads_touching'])
            s = ('read-supported' if n_c >= a.min_cross else
                 'possible assembly join' if n_c == 0 and n_t >= a.min_cross else 'too few reads')
        st.setdefault(j['id'], {'code': j['code'], 'runs': '', 'junctions': []})['junctions'].append(
            {'contig': j['contig'], 'pos': int(j['pos']), 'left': j['left'], 'right': j['right'],
             'crossing_reads': n_c, 'reads_touching': n_t, 'status': s})
    with open(f'{D}/strand.json', 'w', encoding='utf-8', newline='\n') as f:
        json.dump(st, f, indent=1)
        f.write('\n')
    nj = sum(len(v['junctions']) for v in st.values())
    print(f'outside.json: {len(out)} copies, {len(positions)} positions; strand.json: {len(st)} intervals, {nj} junctions')


if __name__ == '__main__':
    main()
