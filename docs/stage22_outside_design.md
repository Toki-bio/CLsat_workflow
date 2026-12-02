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

## Regression targets (Darevskia, run_gb_v2)

- 594 catalogue loci unchanged (byte-identical catalogue files; the stage only adds).
- 151 copies above the control threshold; 43 array tails; 107 outside (102 after the 438-bp rule: 73 near, 29 dispersed).
- P01 (Sval00049 = Sunv00151 = Sarmf00007): empty in mix, armm and unn, in assemblies and reads (val 11 / mix 17 /
  arm 10 + 7 / uni 9 + 6 reads).
- Strand: 55 of 701 loci with a junction (103 junctions); read check 79 crossed by >= 3 reads, 5 not crossed.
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
- Not yet run through the port: `outside_search.sh` (sear on the masked genomes; the one-off output was used as input).

## Open items

- D. valentini Dv3 HiFi path on Monsoon (used 2026-11-16 by night1108/T3_unihifi); the other three are in
  `/scratch/sk4386/darasm/` (`hifi/*.fq.gz`, `reads/*/`).
- `sear` (SINEderella) is kept as the search tool, so the regression against the one-off run can be exact; registered in `lib/satpipe/tools.tsv`.
- Port order: (1) search, control, copies; (2) driver stage + schema; (3) regression on a hard-linked copy of run_gb_v2 on Monsoon; (4) trace, reads, strand, junctions; (5) views; (6) viewer export + page; (7) synthetic toy test.
