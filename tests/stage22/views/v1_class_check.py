"""Control for the 5 copies that the stage classes array_part (v2 438-bp rule) and the one-off classed near (v1):
rerun steps 2-4 locally with the one-off v1 class for every copy; then stacked/ and copy_checks.tsv must match the
published files in full (107 + 107 rows), and flank_self_similarity.tsv (computed, no table given)
must match tables/flank_self_similarity.tsv. Usage: python v1_class_check.py <out_dir> (after local_regression.py inputs)."""
import os, sys, shutil, glob
H = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(H, '..', '..', '..', 'satpipe', 'stages', '08_outside'))
import outside_views as V
PUB = 'C:/work/CLsat-viewer/solos'; TAB = 'C:/work/CLsat/review/results_revision/solos/tables'
out = sys.argv[1]; tr = os.path.join(out, 'trace')        # trace folder made by local_regression.py
v1 = {r['id']: r['class'] for r in V.read_tsv(f'{TAB}/solo_copies_classified.tsv')}
CP = V.read_tsv(os.path.join(H, 'remote', 'classified.tsv'))
for r in CP: r['class'] = v1[r['id']]
CONS = {V.rid(d): s.upper().replace('-', '') for d, s in V.read_fasta(f'{PUB}/subsubfamily_consensuses_AAAGAAG.fasta')}
ALN = {r['id']: V.read_fasta(f"{PUB}/aln/{r['id']}.fa") for r in CP}
vo = os.path.join(out, 'views_v1')
if os.path.exists(vo): shutil.rmtree(vo)
print(V.views_from_aln(vo, CP, ALN, CONS, tr))
pubs = sorted(glob.glob(f'{PUB}/stacked/*.stacked.fa'))
same = sum(open(f, 'rb').read() == open(os.path.join(vo, 'stacked', os.path.basename(f)), 'rb').read() for f in pubs
           if os.path.exists(os.path.join(vo, 'stacked', os.path.basename(f))))
print('stacked identical', same, 'of', len(pubs), '; made', len(os.listdir(os.path.join(vo, 'stacked'))))
print('flank_self_similarity identical:', open(f'{TAB}/flank_self_similarity.tsv', 'rb').read() == open(os.path.join(vo, 'flank_self_similarity.tsv'), 'rb').read())
print('copy_checks identical:', open(f'{TAB}/copy_checks.tsv', 'rb').read() == open(os.path.join(vo, 'copy_checks.tsv'), 'rb').read())
