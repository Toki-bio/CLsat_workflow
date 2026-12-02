# Stage 22 `outside`: CLsat copies outside the cataloged arrays, strand junctions, and their viewer layer

Branch `stage20-outside-copies` (from main 74be537), 2026-12-02. Owner request (CLsat revision): add the copies of a
family found outside the cataloged arrays, with their orthology, to the run and the viewer, produced by the workflow
itself; give head-to-head (inverted) junctions inside arrays a status of their own.

## Why a stage (and not data patched into the viewer)

The analysis exists as one-off scripts (CLsat review `results_revision/solos/scripts/`, KIT
`/data/V/toki/clsat_map/solo_orth_2026-11-18/`): masked-genome search, copy classes, flank orthology, cross-assembly
trace, HiFi read check, strand scan, junction read check, alignment views. It must become reproducible from a run:
one config block, the run's own catalogue as input, DONE markers, outputs in the run directory, viewer files built by
`satpipe viewer` like the C1-C7 candidates of stage 20.

## Contract

Off by default (`outside.enabled: false`): no published output changes. Inputs: the run's catalogue
(`catalogue/MASTER.loci.segmented.bed`, `regions/locus_master.tsv`), genomes, family consensuses, sub-subfamily
consensuses (anchored, stage 21), optional HiFi reads per genome (`outside.reads.<code>`: BAM or FASTQ list).

Steps (each its own script under `satpipe/stages/08_outside/`, driver `lib/satpipe/st_22_outside.sh`):

| Step | What | Output (in `<run>/outside/`) |
|---|---|---|
| a search | mask the catalogue loci (bedtools maskfasta), search each genome with every doubled family consensus by `sear -m -k <q> <genome> 0.25 65 0` (SINEderella, the tool of the one-off run), and the same with `outside.control_shuffles` (5) dinucleotide-shuffled consensuses; hits of the families merged within 30 bp, every cluster rescored with ssearch36 (-z 3, fixed statistics) against the sub-subfamily consensuses (real) or the shuffled ones (control); threshold = `outside.min_bits` (60, above every control cluster) | `clusters_all.tsv`, `control_counts.tsv` |
| b copies | merge hits per strand-independent interval; classes by distance to the nearest catalogue locus: `array_part` (gap <= one expansion window = `expansion.step_mono` x mono, 438 bp for CLsat), `near` (<= `outside.near_bp`, default 20000), `dispersed`; haplotype-duplicate rule as stage 16 | `copies.tsv` (id `S<code><n>`) |
| c rescan | per-window bitscores of every copy +- flank with the stage-13 scan (viewer tracks), sub-subfamily by the stage-18 bin call | `OUT_<fam>.bits.tsv`, `OUT_FLANK.bits.tsv`, `subfamily.tsv` |
| d strand | strand of the best family hit in windows of one monomer at half-monomer steps, for every catalogue locus and every copy; a junction = a run of >= `outside.junction_min_windows` (4) windows on one strand meeting a run of >= 4 on the other | `strand_runs.tsv`, `junctions.tsv` |
| e orthology | (1) stage-19 flank classes and pairs (unchanged rules); (2) trace: nearest single-copy 400-bp window 0-4.6 kb out on each side, located in every other genome (megablast, clear best hit reaching the inner end), the stretch between = present / empty / other sequence / one flank / not found | `flanks.json` rows, `trace.tsv` |
| f reads (if reads given) | (1) copies with single-copy windows on both sides: reads holding both windows (25-mer fishing, words seen >= 5 times in a 50,000-read sample dropped), allele length and CLsat between them, read assigned to the subgenome it matches best; (2) junctions: reads mapped to +-5 kb windows, junction crossed when one alignment runs 1 kb past it on both sides at >= 98 %, with control points | `reads.tsv`, `junction_reads.tsv` |
| g views | per copy: copy vs tiled sub-subfamily consensus (anchored frame), stacked monomers with coverage/identity, cross-assembly alignment in consensus orientation with the consensus row; BED marks (flanks, monomers with coverage and identity, unaligned start, insertion from empty sites); checks (`copy_checks.tsv`) | `views/` |

## Viewer

`satpipe viewer` appends copies like candidates (rows, assignment, bits, flank background), with flags
`OUTSIDE_ARRAY_PART`, `OUTSIDE_NEAR`, `OUTSIDE_DISPERSED`; new JSON products `outside.json` (class, nearest array,
trace per genome, read alleles, checks, links to `views/`) and `strand.json` (strand runs and junctions with read
support, for every locus). Page: a filter catalogue / outside copies; in the locus panel a strand track, junction marks
(`inverted junction, read-supported` / `possible assembly join`), the trace and read tables, and the three alignment
links (MSA-viewer).

## As built (branch, 2026-12-02)

Driver `lib/satpipe/st_22_outside.sh`, scripts in `satpipe/stages/08_outside/`, in run order:

| Step | Script | Output in `<run>/outside/` |
|---|---|---|
| queries | `outside_queries.sh` | `q/<fam>x2.fa`, `q/shuf<k>_<fam>x2.fa` (helpers in `q/src/`) |
| a search | `outside_search.sh` per genome (resumes finished queries) | `search/` |
| b copies | `outside_copies.sh`, `outside_classify.sh` | `copies/clusters_all.tsv`, `copies/control_counts.tsv`, `removed.bed`, `copies.tsv` |
| c scan | stage-20 `candidate_scan.py`, `candidate_flank5k.py` with one-monomer windows for copies (`--win-mono 1`, `--cover-end`: a last window reaches the copy end; stage 20 keeps two-monomer windows); `outside_call.py` sets family and sub-subfamily from the whole-copy rescoring (the scan's two-monomer windows give 0 bits to copies shorter than two monomers) | `scan/` (+ `scan/flags.tsv`) |
| e1 orthology | stage-19 `rebuild_ortho_segmented.py`, unchanged, with the run's `orthology.*` | `ortho/` |
| e1b positions | `outside_positions.sh` | `positions.tsv` |
| d strand | `outside_strand.sh` (catalogue loci + near/dispersed copies) | `strand/runs.tsv`, `strand/junctions.tsv` |
| e2 trace | `outside_trace.sh` (`outside.trace`) | `trace/`, BLAST databases in `outside.blast_db_dir` |
| f reads | `outside_points.py`, `outside_junction_reads.sh`, `outside_readcheck.sh` (only with `outside.reads`) | `points.tsv`, `junction_reads/crossing.tsv`, `readcheck/reads.tsv` |
| g views | `outside_views.py` (flank self-similarity computed in place) | `views/` (aln, flanks, orth, traced, stacked, boundaries, copy_checks.tsv, flank_self_similarity.tsv) |
| h json | `outside_json.py` | `outside.json`, `strand.json` |

Viewer: `satpipe viewer` merges `outside/scan/candidates_summary.json` into the candidate rows (phase `mergeout`, flag
`OUTSIDE_<CLASS>`, sorted after the candidates), appends their bit and flank tracks, keeps them out of the catalogue
counts (`counts.outside` only when present, so other runs' files stay byte-identical), and copies `outside.json`,
`strand.json` and `views/` to `<viewer>/outside/`. Page (`satpipe/viewer_html/index.html`, vendored from CLsat-viewer
109b38c; not yet ported back to the public site): the three flags, a list group, and a per-locus panel (strand track,
junctions with read status, copy class, position, trace, read alleles, MSA-viewer links).

Viewer without stage-22 output (Monsoon `stage22_test/t11.sh`, `t12.sh`, hard-linked copy `run_gb_v2_view0`): 21
files; 20 byte-identical to the published `run_gb_v2/viewer` and to the same build with the code before the viewer edits
(ccfb137); only `index.html` differs (the page change).

## Regression targets (Darevskia, run_gb_v2)

- 594 catalogue loci unchanged (byte-identical catalogue files; the stage only adds).
- 151 copies above the control threshold; 43 array tails; 107 outside (102 after the 438-bp rule: 73 near, 29 dispersed).
- P01 (Sval00049 = Sunv00151 = Sarmf00007): empty in mix, armm and unn, in assemblies and reads (val 11 / mix 17 /
  arm 10 + 7 / uni 9 + 6 reads).
- Strand: 103 junctions in 57 of 701 intervals; read check 79 crossed by >= 3 reads, 5 not crossed.
- Toy (synthetic, tests/toy): an inserted copy with an empty site in a second genome, an inverted array, a copy 200 bp
  from an array end; each must be classified as built.

## Port tests (Monsoon, `/scratch/sk4386/satpipe_final/stage22_test/`, 2026-12-02)

- `outside_queries.sh` on `run_gb_v2/tables/families.tsv`: the four doubled real queries are identical (md5) to the
  one-off `solos/q/`; the 20 shuffled queries differ, because the one-off shuffled `solos/scripts/fam4.fa`, whose
  consensuses start at another rotation than the run's (AAAGAAG start). The stage shuffles the run's own consensuses;
  the controls only set the threshold, which the classify step re-checks (it stops if any control >= `min_bits`).
- `outside_copies.sh` on the one-off search output (`solos/res/full`, `solos/q`): `clusters_all.tsv` byte-identical to
  the one-off (3,694 clusters, real + 5 controls) (job 34568689, `t2.sh`).
- `outside_classify.sh` (MIN_BITS 60, TAIL_MONO 3, NEAR_BP 20000, removed = the 1 hapdup REMOVED locus from
  `regions/hapdup.tsv` + `locus_master.prehapdup.tsv`): best control 59.4 bits; 151 kept = 48 array_part, 73 near,
  29 dispersed, 1 hapdup_array. Per ID identical to the review table `solo_copies_classified_v2.tsv` (43 edge + 5
  array_part there = 48 array_part here) (`t3.sh`).
- `outside_search.sh`: the masked loci are identical to the one-off (`unn.loci.bed`, 101 loci, 17,383,812 bp), but
  hits are not byte-reproducible: `sear` runs `ssearch36 -z 11` (shuffled-library statistics, clock seed), so the same
  command twice differs (whole unn genome: 70/72, 115/115, 110/109, 105/104 hits for CLsat1-4; job 34568721, `t7.sh`).
  A few-contig toy bank also changes the fitted statistics (2 unn contigs: 155 CLsat1 hits against 11 from the
  whole-genome run on those contigs), so toy runs are for plumbing only. The search is therefore checked at the
  distribution level (whole stage on run_gb_v2: kept copies against the 151), and the steps after it exactly.
- `outside_strand.sh` on the one-off interval list (`tables/scan_all.tsv`, 701 intervals, 944,759 windows): junctions
  (interval, assembly, position) and the run labels identical to the one-off `junctions.tsv`: 103 junctions in 57
  intervals (job 34568725, `t9.sh`). The one-off `strand_runs.tsv` split runs on family as well and so counted 101
  junctions in 55 loci (L112.2 unv and L48 unn have a junction only under the strand rule); the stage uses the strand
  rule everywhere.
- `outside_points.py` (control points, seed 7, 7 per assembly, >= 20 kb, 5 kb inside): identical to the one-off
  `jr_points.tsv` in five assemblies; in unv the pool now excludes L112.2 (a junction locus that the one-off pool still
  allowed, and did not draw), so the unv sample differs. The read-check regression uses the one-off points file.
- Junction reads on KIT (one-off `jr_points.tsv`, same BAMs): `crossing.tsv` identical for all 145 points (103
  junctions, 42 controls); mapped lines per animal equal to the one-off (val 22,405, mix 31,571, arm 70,123, uni 369,496).
- Trace on KIT (29 dispersed copies): `status.tsv`, `regions.tsv`, `flanks_used.tsv` identical; 18 of 19 alignments
  identical, Sarmm00059 differs in mafft gap placement only (same input; the port's result reproduced by 3 reruns).
- `outside_views.py` (Monsoon `stage22_test/views_port/`, job 34568908, re-checked independently): aln 302/302,
  flanks 151/151, orth 11/11, traced 118/118 files identical to CLsat-viewer `solos/`; stacked 102/107, the 5 missing are
  the copies that the 438-bp rule moved from near to array_part (with the old classes 107/107 and copy_checks.tsv identical).
- Trace and junction reads: regression on KIT (`/data/V/toki/clsat_map/stage22_port_test/run.sh`, same genomes, BLAST
  databases and reads as the one-off).

## Open items

- D. valentini Dv3 HiFi path on Monsoon (used 2026-11-16 by night1108/T3_unihifi); the other three are in
  `/scratch/sk4386/darasm/` (`hifi/*.fq.gz`, `reads/*/`).
- `sear` (SINEderella) is kept as the search tool, so the regression against the one-off run can be exact; registered in `lib/satpipe/tools.tsv`.
- Port order: (1) search, control, copies; (2) driver stage + schema; (3) regression on a hard-linked copy of run_gb_v2 on Monsoon; (4) trace, reads, strand, junctions; (5) views; (6) viewer export + page; (7) synthetic toy test.

## One-monomer windows for copies (owner 2026-12-02)

`candidate_scan.py` / `candidate_flank5k.py` take `--win-mono` (default 2, the stage-20 rule) and `candidate_scan.py`
`--cover-end`; stage 22 scans copies with `--win-mono 1 --cover-end`, so a copy shorter than two monomers still gets
window bars. Control (Monsoon `stage22_test/tp4.sh`, job 34568991): stage 20 rerun with the edited scripts on run_gb_v2
gives `candidates_summary.json`, `CAND_CLsat1-4.bits.tsv` and `CAND_FLANK.bits.tsv` byte-identical to the published run.

## Threshold 65 bits (owner 2026-12-02)

The whole-stage run on run_gb_v2 (Monsoon `stage22_test/run_gb_v2_s22`, job 34568926) made its own shuffled controls
from the run's family consensuses (AAAGAAG frame); one control cluster reached 62.4 bits (unn, shuf1, CLsat2, 185 bp,
71 %), so the classify step stopped at MIN_BITS 60, as designed. The one-off controls (shuffled from `fam4.fa`, another
rotation) reached 59.4. Real copies: none between 58.8 and 67.7 bits; 151 at >= 60 and the same 151 at >= 65 (same
intervals as the one-off apart from two ends moved by sear noise: JAWDKN010000111.1 end 1047542 vs 1047521,
JAWDKO010000013.1 start 92523 vs 92550). Owner's decision: `outside.min_bits` = 65.

## Self-test threshold (owner 2026-12-02, replaces the fixed 65)

`outside_classify.sh`: each control search (genome x shuffled replicate) gives its best rescored cluster; a Gumbel
distribution fitted by moments to these maxima gives the score one search exceeds once in `outside.control_rarity`
(1000) searches; never below the highest control seen (+0.1). `outside.min_bits` set = fixed threshold instead.
Output `outside/threshold.tsv` (fit, threshold, real clusters within `outside.borderline_bits` = 5 bits), copied into
`outside.json` and shown in the copy panel. Test on the whole-stage clusters (run_gb_v2_s22): 30 searches, mean 54.04,
sd 2.49, highest 62.4 -> threshold 66.3, 151 kept, borderline 4 (Sarmm00081 67.7, Sunv00074 70.3, Smix00241 70.7,
Sarmm00041 70.7). Same rule on the one-off controls: highest 59.4 -> 65.4. Fixed 60 on the new controls stops (62.4).

## Stable copy ids (owner 2026-12-02)

The search numbers every cluster, including those below the threshold, so its ids move with the search noise (106 of
151 renamed between the one-off and the stage run). `outside_classify.sh` now renumbers the kept copies
`S<code>00001..` per genome in the assembly's contig order (`.fai`) and start; `outside/copy_ids.tsv` = id, search
cluster, place; `outside_call.py --ids` maps the rescoring hits (named by cluster) to the ids. Orthology of copies runs
on the near and dispersed copies only, as in the one-off (array parts lie on the arrays' own flanks).

## Whole-stage run with self-test, orthology fix and stable ids (Monsoon job 34571010, repo 7c4c386)

`stage22_test/run_gb_v2_s22` (hard-linked copy of run_gb_v2; original md5-guarded, untouched): threshold 66.3 bits
(self-test; 30 control searches, highest 62.4), 151 copies, every one overlapping a one-off copy with the same class
(48 array_part / 73 near / 29 dispersed / 1 hapdup_array); borderline Smix00020 70.7, Sunv00003 70.3, Sarmm00008 70.7,
Sarmm00028 67.7. Strand: 103 junctions in 57 intervals. Positions: 10 = the one-off's 11 minus Sarmm00054-Smix00233
(old ids), whose flanks the current stage-19 single-copy rule (e45eeb2) classes masked. Cross-assembly views 57 = the
one-off's 59 minus Sarmm00044 and Smix00136 (now array_part, not traced). `outside/old_to_new_ids.tsv` (151 rows, one
to one; copy in the review tables as `old_to_new_ids_stage22.tsv`).
