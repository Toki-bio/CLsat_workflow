#!/usr/bin/env python3
"""Stage 22 outside, step f2 input: junction points and control points for the junction read check.

Junction points: one per junction of outside_strand.sh (<id>_j<k>, k counted per interval in file order).
Control points: per assembly (in order of first appearance in the catalogue intervals), up to N_CONTROL catalogue
intervals of >= MIN_LEN bp that have no junction, drawn with random.sample; in each, one position drawn with
random.randint between start0 + MARGIN and end - MARGIN (<id>_c; the drawn number is written as pos1 unchanged, as
in the one-off, so the point lies MARGIN or MARGIN + 1 bp inside). Python's random with a fixed seed, so the one-off
CLsat sample (seed 7, 7 per assembly, 20 kb, 5 kb; session 2026-12-01) is reproduced exactly from the same inputs.
Python, not awk: the sample must match Python's random.sample/randint stream.

Usage: outside_points.py <junctions.tsv> <catalogue_intervals.tsv> <out.tsv> [--seed 7] [--n 7] [--min-len 20000]
         [--margin 5000]
  junctions.tsv        outside_strand.sh output: id code contig pos1 left right
  catalogue_intervals  id code contig start0 end (catalogue loci only)
Output: name code contig pos1 kind(junction|control)
"""
import argparse
import random


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('junctions'); ap.add_argument('intervals'); ap.add_argument('out')
    ap.add_argument('--seed', type=int, default=7); ap.add_argument('--n', type=int, default=7)
    ap.add_argument('--min-len', type=int, default=20000); ap.add_argument('--margin', type=int, default=5000)
    a = ap.parse_args()
    if a.min_len < 2 * a.margin + 1:
        ap.error('--min-len must exceed 2 x --margin (a control point is drawn between the margins)')
    random.seed(a.seed)
    rows, k, inv = [], {}, set()
    with open(a.junctions, encoding='utf-8') as f:
        for line in f:
            x = line.rstrip('\n').split('\t')
            if len(x) < 4:
                continue
            k[x[0]] = k.get(x[0], 0) + 1
            inv.add(x[0])
            rows.append(f'{x[0]}_j{k[x[0]]}\t{x[1]}\t{x[2]}\t{x[3]}\tjunction')
    by = {}
    with open(a.intervals, encoding='utf-8') as f:
        for line in f:
            x = line.rstrip('\n').split('\t')
            if len(x) < 5 or x[0] in inv or int(x[4]) - int(x[3]) < a.min_len:
                continue
            by.setdefault(x[1], []).append(x)
    for code, v in by.items():
        for x in random.sample(v, min(a.n, len(v))):
            p = random.randint(int(x[3]) + a.margin, int(x[4]) - a.margin)
            rows.append(f'{x[0]}_c\t{code}\t{x[2]}\t{p}\tcontrol')
    with open(a.out, 'w', encoding='utf-8', newline='\n') as o:
        o.write('\n'.join(rows) + ('\n' if rows else ''))
    print(f'{len(inv)} intervals with junctions, {k and sum(k.values()) or 0} junction points, '
          f'{len(rows) - sum(k.values())} control points')


if __name__ == '__main__':
    main()
