"""Local regression of outside_views.py steps 2-4 (cross-assembly views, insertion bounds, BED marks, stacked,
copy checks) against the published one-off files, taking the published aln/<id>.fa as the copy-vs-consensus
alignments (steps 1, which need genomes, samtools and mafft, are tested on Monsoon by monsoon_run.sh).
Inputs (one-off):
  copies       tests/stage22/views/remote/classified.tsv  = Monsoon stage22_test/classified.tsv (stage-22 classify
               on the one-off clusters; per id identical to tables/solo_copies_classified_v2.tsv)
  trace dir    built here: aln/ from kit_2026-12-01/out_all|out_near|out_near2/aln/*.aln.fa, status.tsv and
               flanks_used.tsv = status_dispersed_viewer + out_near + out_near2 (identical to the published traced/)
  consensuses  CLsat-viewer/solos/subsubfamily_consensuses_AAAGAAG.fasta
  self-sim     review tables/flank_self_similarity.tsv
Usage: python local_regression.py <out_dir>"""
import os, sys, shutil, glob
H = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(H, '..', '..', '..', 'satpipe', 'stages', '08_outside'))
import outside_views as V
PUB = 'C:/work/CLsat-viewer/solos'
KIT = 'C:/work/CLsat/review/results_revision/solos/kit_2026-12-01'
TAB = 'C:/work/CLsat/review/results_revision/solos/tables'
out = sys.argv[1]
if os.path.exists(out): shutil.rmtree(out)
tr = os.path.join(out, 'trace'); os.makedirs(os.path.join(tr, 'aln'))
for d in ('out_all', 'out_near', 'out_near2'):
    for fn in glob.glob(f'{KIT}/{d}/aln/*.aln.fa'): shutil.copyfile(fn, os.path.join(tr, 'aln', os.path.basename(fn)))
for name, parts in (('status.tsv', ['status_dispersed_viewer.tsv', 'out_near/status.tsv', 'out_near2/status.tsv']),
                    ('flanks_used.tsv', ['flanks_dispersed_viewer.tsv', 'out_near/flanks_used.tsv', 'out_near2/flanks_used.tsv'])):
    with open(os.path.join(tr, name), 'wb') as o:
        for p in parts: o.write(open(f'{KIT}/{p}', 'rb').read())
CP = V.read_tsv(os.path.join(H, 'remote', 'classified.tsv'))
CONS = {V.rid(d): s.upper().replace('-', '') for d, s in V.read_fasta(f'{PUB}/subsubfamily_consensuses_AAAGAAG.fasta')}
SELF = {r['id']: r['flag'] for r in V.read_tsv(f'{TAB}/flank_self_similarity.tsv')}
ALN = {r['id']: V.read_fasta(f"{PUB}/aln/{r['id']}.fa") for r in CP}
vo = os.path.join(out, 'views')
print(V.views_from_aln(vo, CP, ALN, CONS, tr, SELF))
