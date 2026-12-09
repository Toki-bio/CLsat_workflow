# satpipe configuration reference

Generated from `satpipe/schema.py` by `satpipe config --schema-doc`; do not edit by hand.

Relative paths are resolved against the directory that holds the config file. Unknown keys are errors. Defaults are the values of the published Darevskia run.

| key | type | required | default | meaning |
|---|---|---|---|---|
| `run_name` | str | yes |  | Name of the run; used in the manifest and in output file names. |
| `out_dir` | path | yes |  | Run directory. Every stage writes to <out_dir>/<stage>/. |
| `genomes` | map -> path | yes |  | Species/assembly code -> genome FASTA. The code is used in every locus name (`code|scaffold:start-end`), so keep it short and free of `|`, `:` and `-`. |
| `inputs.trf_dat` | map -> path |  |  | Code -> TRF `.dat` file for that genome. When given for every genome, stage 02 (TRF scan) is skipped. The published Darevskia run starts here. |
| `inputs.seeds` | map -> path |  |  | Family -> seed BED6 (0-based). When given for every family, stages 03-10 are skipped and the run starts at expansion (stage 11). |
| `families.<key>` | map of blocks | yes | | One block per satellite family. |
| `families.<key>.consensus` | path | yes |  | Single-record FASTA with one monomer of the family consensus. |
| `families.<key>.mono` | int | yes |  | Monomer length in bp. Drives every window size (3xMONO walk, 2xMONO scan window, D3 widths, viewer step). Should equal the consensus length; `satpipe check` warns if it does not. |
| `families.<key>.colour` | str |  |  | Display colour for the viewer (hex). Optional. |
| `references.rotated_consensus` | path |  |  | Phase-rotated family consensuses prepended in Step 8 (`CLsat_cons.rot` in the Darevskia run). Prepending makes each reference win centroid election for its family. If absent the driver derives it by applying the Step-5 rotation to each `families.*.consensus` and records that deviation in the manifest. |
| `discovery.trf` | str |  | `2 5 7 80 10 50 2000` | TRF parameters: match mismatch delta PM PI minscore maxperiod. |
| `discovery.period` | list of int x2 |  | `[80, 300]` | Motif period range [min, max] accepted by Step 3. |
| `discovery.min_copies` | int |  | `10` | Minimum TRF copy number for a motif (Step 3). |
| `discovery.monomerize` | bool |  | `True` | Step 3b: replace a motif that is k tandem copies of a shorter unit (TRF reporting an array at a multiple of its unit, e.g. 292 for a 146-letter unit) by one unit. Test: the motif against itself rotated by len/k, banded global alignment, identity >= monomer_min_id; units never shorter than period[0]. Added 2026-10-18; the published run had no such step (set false to reproduce it exactly). |
| `discovery.monomer_min_id` | float |  | `0.7` | Step 3b: minimum self-identity (motif vs itself rotated by one unit) to call a motif k units. Random and AT-rich random sequence of motif lengths stays far below (0 of 2 000 called in the 2026-10-18 test). |
| `discovery.simple_repeat_cov` | int |  | `50` | Step 4: motifs whose own TRF re-scan covers more than this many bp are dropped as simple repeats. |
| `discovery.strand` | one of `plus`, `both` |  | `plus` | Step 5 canonical rotation and vsearch clustering strand. The published run is plus-only (deliberate; it is what left L541 unclustered). |
| `discovery.large_scaffolds` | one of `skip`, `chunked` |  | `skip` | Scaffolds longer than finalisation.large_scaffold_bp: skip = left out of discovery and scanned only by stage 02b, which keeps candidates matching the given family consensuses (published behaviour); chunked = stage 02 scans them in overlapping chunks (run_chunked.sh, finalisation.chunk_bp / overlap_bp / trf_timeout / min_piece_bp), writes the calls into trf/<code>.dat in genome order in plain TRF -h format (first 15 fields, Sequence: line), so discovery (stages 03-08) sees them; stage 02b then has no scaffold left. Use for chromosome-level assemblies. Added 2026-12-09. |
| `discovery.cluster_id` | float |  | `0.9` | vsearch identity for per-species clustering (Step 6). |
| `discovery.cross_cluster_id` | float |  | `0.9` | vsearch identity for cross-species clustering (Step 8). |
| `family_assignment` | path | yes |  | Curated TSV: `cluster<TAB>family[<TAB>note]`, cluster = vsearch cluster number from Step 8. Validated at stage 09: every listed cluster must exist, every family must have at least one cluster; unassigned clusters are reported with sizes and best-consensus bits for the curator. |
| `expansion.min_bits` | float |  | `50` | --min-bits: minimum ssearch36 bits to accept a window. |
| `expansion.min_aln_frac` | float |  | `0.67` | --min-aln-frac: fraction of the window (win_mono x MONO) that must align. |
| `expansion.step_mono` | int |  | `3` | --step-monomers: dense-walk step, in monomers. |
| `expansion.win_mono` | int |  | `3` | --win-monomers: probe window width, in monomers. |
| `expansion.query_repeat` | int |  | `2` | --query-repeat N: the ssearch36 query is N+1 tandem copies of the consensus. |
| `expansion.probe_mono` | int |  | `100` | --probe-monomers: coarse-probe initial step, in monomers. |
| `expansion.probe_min_step` | int |  | `50` | --probe-min-step: coarse-probe minimum step, in monomers. |
| `expansion.max_steps` | int |  | `500` | --max-steps: dense-walk cap per direction (0 = unlimited). |
| `expansion.to_scaffold_ends` | bool |  | `False` | --to-scaffold-ends. |
| `expansion.jobs` | int |  | `16` | --jobs: GNU parallel workers. |
| `scan.win_mono` | int |  | `2` | Scan window width in monomers (--scan-win-bp = win_mono x MONO). |
| `scan.step_mono` | int |  | `1` | Scan step in monomers (--scan-step-bp = step_mono x MONO). |
| `scan.min_bits` | float |  | `0` | --scan-min-bits: minimum bits to emit a scan row. |
| `arbitration.delta` | float |  | `20` | DELTA: seed/rescan contradiction threshold (UNIQUE_SEED_CONTRADICTION at delta <= -DELTA). |
| `arbitration.delta_ambig` | float |  | `15` | DELTA_AMBIG: ambiguity flag threshold. |
| `arbitration.seg_bin` | int |  | `1000` | SEG_BIN: D3b bin width in bp. |
| `arbitration.seg_min_run` | int |  | `10` | SEG_MIN_RUN: minimum run of bins to start a segment. |
| `arbitration.seg_min_locus` | int |  | `2000` | SEG_MIN_LOCUS: segments shorter than this are handled per `short_segments`. |
| `arbitration.short_segments` | one of `drop`, `merge` |  | `drop` | SEG_SHORT: `drop` is the published behaviour; `merge` folds short segments into the longer neighbour. |
| `arbitration.bin_min_bits` | float |  |  | BIN_MIN_BITS: a 1-kb bin counts as satellite when its best window reaches this many bits (used by the bin-majority family rule). Absolute scores depend on the monomer length and the scoring, so set it per satellite. Default: expansion.min_bits. |
| `arbitration.max_gap_monomers` | int |  | `100` | MAX_GAP_MONO: a run of non-satellite 1-kb bins (best window under bin_min_bits) at least this long, in monomers x the longest family monomer, cuts a locus; the gap belongs to no locus. Shorter gaps stay inside the locus and are reported (gap_bins). 0 = never cut. Not in the published run (author's decision 2026-10-26: 100 monomers = 14.6 kb for CLsat). |
| `arbitration.bin_share` | float |  | `0.75` | BIN_SHARE: segments, seed conflicts and unseeded loci take the family that wins most 1-kb bins (bins whose best window reaches arbitration.bin_min_bits); the call is _AMBIGUOUS when that family holds less than this share of the bins. Not in the published run, which used the locus-wide maximum window (author's decision 2026-10-25). |
| `hapdup.pairs` | list of list |  |  | Pairs of genome codes that are the two haplotype copies of one animal, e.g. [[unif, unim], [armf, armm]]. |
| `hapdup.edge_tol` | int |  | `100` | bp at each contig end that the loci may leave uncovered and still count as array-only. |
| `hapdup.min_qcov` | float |  | `0.95` | Minimum share of the array-only contig covered by the hit. |
| `hapdup.min_ident` | float |  | `0.99` | Minimum gap-compressed identity (1 - minimap2 de) of the hit. |
| `hapdup.min_tovl` | float |  | `0.5` | Minimum share of the partner stretch inside anchored partner loci. |
| `orthology.flank_bp` | int |  | `600` | FLANK: flank length extracted outward from each array edge. |
| `orthology.guard_bp` | int |  | `0` | GUARD: extra distance a flank must keep from another locus. |
| `orthology.min_aln` | int |  | `200` | Minimum aligned length for an ortholog hit. |
| `orthology.min_pid` | float |  | `80.0` | Minimum percent identity for an ortholog hit. |
| `orthology.tandem_mask` | bool |  | `True` | Mask flank letters inside any TRF array of the genome (the run's genome-wide TRF calls, every period) before the copy test and the ortholog search; a flank with fewer than min_aln unmasked letters is class 'tandem', no anchor (author's decision 2026-11-08). The published run had no mask. |
| `orthology.single_copy` | bool |  | `True` | An anchor flank must be single copy in its own whole genome: no second place (another locus flank by ssearch36, or anywhere by minimap2, sensitive seeding k13 w4) with >= copy_min_pid over >= copy_min_aln; else class 'repeated' (author's decision 2026-11-08). The published run did not test this. |
| `orthology.copy_min_pid` | float |  | `80.0` | Identity (%) of a second copy for single_copy. |
| `orthology.copy_min_aln` | int |  | `0` | Aligned letters of a second copy for single_copy (0 = min_aln). |
| `orthology.clear_margin` | float |  | `0.9` | Clear best hit: in each target genome the best locus must beat the second-best locus, second < clear_margin x best bits; ties never decide. 0 = the published rule (best bits, first hit wins a tie). |
| `orthology.reciprocal` | bool |  | `True` | Keep a pair only if each locus is the other's clear best hit (one-way hits are listed in ortho/ortho_oneway.tsv). Needs clear_margin > 0. |
| `orthology.repeat_mask` | bool |  | `True` | Instead of dropping a flank that is not single copy, mask (N) its pieces >= mask_min_aln letters that have another copy in the own genome (minimap2), and its catalogue-satellite pieces; the flank anchors on the letters left; fewer than min_aln left = class 'masked' (author's decision 2026-11-08). Needs single_copy and tandem_mask. |
| `orthology.mask_min_aln` | int |  | `100` | Shortest repeated piece that repeat_mask masks. |
| `orthology.extend_steps` | list of int |  | `[600, 3000, 5000]` | Extend on demand: flanks still unresolved (tandem / masked / satellite / low-complexity / telomeric) are retried at the next length; a flank stops at the middle of the gap to the next locus. [] = one length, flank_bp. Needs repeat_mask. The owner's rule 2026-11-08: [600, 3000, 5000]. |
| `subfamily.consensuses` | path |  |  | Directory of per-sub-subfamily consensus FASTA files (`subx/` in the Darevskia run) or one multi-record FASTA. Optional: without it the stage is skipped. |
| `subfamily.members` | map -> list |  |  | Family -> list of its sub-subfamily names (the FAMSUBS table). Each family listed must exist in `families`. |
| `subfamily.confident_delta` | float |  | `10` | Margin over the second-best sub-subfamily for a confident call: bits with method `boundary`, percentage points of the share with method `bins`. |
| `subfamily.method` | one of `boundary`, `bins` |  | `boundary` | How a locus gets its sub-subfamily. `boundary` (the published rule, `assign_subfamily.sh`): the 2-monomer window at the array boundary, highest bits wins. `bins` (`assign_subfamily_bins.sh`, owner's decision 2026-11-11): the whole array in 1-kb pieces (a last piece under 300 bp is dropped), each piece searched against the sub-subfamily consensuses of the locus family; the locus takes the sub-subfamily that wins the most piece length (equal lengths: the one first reached from the locus start). `locus_subfamily.tsv` keeps its 9 columns (bits = share x 100, delta in percentage points, pct_id NA) and gains share, counted_bp, n_pieces, runner_up, runner_share; the pieces are in `regions/subfamily_bins.tsv`. ssearch36 threads: `expansion.jobs`. |
| `terminal.window_mono` | float |  | `1.5` | Window into the array from each terminus, in monomers. |
| `terminal.edge_tol` | int |  | `10` | EDGE_TOL: tolerated gap between alignment and array edge, bp. |
| `finalisation.large_scaffold_bp` | int |  | `50000000` | Scaffolds longer than this are TRF-scanned in overlapping chunks (the published run needed this for one 85.8 Mb unp scaffold). |
| `finalisation.chunk_bp` | int |  | `2000000` | Chunk size for the chunked TRF scan. |
| `finalisation.overlap_bp` | int |  | `50000` | Chunk overlap for the chunked TRF scan. |
| `finalisation.trf_timeout` | int |  | `1800` | Seconds after which a chunk's TRF run is stopped and the chunk bisected (the published run's chunk 44 of the 85 Mb scaffold did not finish in practical time: TRF run time grows quadratically on some real satellite arrays, here the CLsat1 array before the telomeric tail; the tail itself scans in 44 s). |
| `finalisation.min_piece_bp` | int |  | `20000` | Pieces shorter than this are no longer bisected; if TRF still times out on them they are listed in unscanned.tsv and left out (never imputed). |
| `finalisation.edge_tol` | int |  | `50` | EDGE_TOL used by edge refinement. |
| `finalisation.rearbitrate` | bool |  | `True` | No effect (kept so old configs load): stage 14 always arbitrates the final catalogue; there is no separate re-arbitration pass. |
| `anchor.family` | str |  |  | Family whose consensus defines the frame. Default: the first family under `families`. |
| `anchor.motif` | str |  | `` | Motif the anchor frame must start with (Darevskia CLsat: AAAGAAG). Empty: the anchor family's consensus is used exactly as given. |
| `anchor.independent` | bool |  | `False` | Families are unrelated (no common frame exists, e.g. different satellites of one genome): each family consensus is its own frame and only sub-subfamilies are rotated, onto their family. Default false: all families must be placeable on the anchor. |
| `anchor.max_motif_mismatch` | int |  | `1` | Mismatches tolerated between the motif and the start of a rotated sequence (diverged families, e.g. CLsat4, may differ by one base). |
| `anchor.min_identity` | float |  | `0.6` | Minimum identity of the local alignment to the anchor for a sequence to be placed; below it the stage fails instead of guessing a frame. |
| `outside.enabled` | bool |  | `False` | Run stage 22. Needs `subfamily.consensuses` (copies are scored against the sub-subfamily consensuses) and the `sear` tool (SINEderella). |
| `outside.min_bits` | float |  |  | Fixed threshold in rescored bits (ssearch36 -z 3 against the sub-subfamily consensuses); the stage stops if a shuffled control cluster reaches it. Not set (default): the self-test threshold of outside.control_rarity. |
| `outside.control_rarity` | int |  | `1000` | Self-test threshold (when outside.min_bits is not set): the score one control search (one genome x one shuffled replicate) exceeds once in this many searches, from a Gumbel fit to the best control cluster of every search; never below the highest control seen. Written with the fit to outside/threshold.tsv (owner 2026-12-02). |
| `outside.borderline_bits` | float |  | `5` | Real clusters within this many bits of the threshold (either side) are listed as borderline in outside/threshold.tsv. |
| `outside.near_bp` | int |  | `20000` | Class `near`: gap to the nearest catalogue locus at most this; farther (or no locus on the contig) is `dispersed`. A gap of at most one expansion window (`expansion.step_mono` monomers) is `array_part`. |
| `outside.control_shuffles` | int |  | `5` | Dinucleotide-shuffled copies of each family consensus searched as controls (0 = none; then min_bits is not checked against a control). |
| `outside.seed` | int |  | `20261111` | Seed of the dinucleotide shuffle. |
| `outside.sear_args` | str |  | `0.25 65 0` | Arguments after `sear -m -k <query> <genome>` (the one-off CLsat run used 0.25 65 0). |
| `outside.merge_gap` | int |  | `30` | Hits of the families closer than this are one cluster. |
| `outside.threads` | int |  | `8` | Threads for the stage's steps (rescoring, strand, trace, read mapping). |
| `outside.strand_win_bits` | float |  | `40` | Strand scan: a window (one monomer at half-monomer steps, best family hit by ssearch36) counts only at or above these bits. |
| `outside.junction_min_windows` | int |  | `4` | A strand junction = a run of at least this many windows on one strand meeting a run of at least this many on the other. |
| `outside.junction_min_reads` | int |  | `3` | Junction status: read-supported with at least this many reads crossing it (one alignment 1 kb past it on both sides at >= 98 % identity); possible assembly join with none crossing while at least this many reads touch the window. |
| `outside.trace` | bool |  | `True` | Trace every near and dispersed copy to the same place in the other assemblies by its nearest single-copy 400-bp flank windows (megablast): present / empty (both windows touch the copy) / place uncertain (a window farther out: an indel in between shifts the place) / other sequence / one flank / not found. |
| `outside.trace_jobs` | int |  | `1` | Copies traced at the same time (each copy: megablast with outside.threads threads, then mafft with one thread). The output does not depend on it (tested: tests/stage22/t18d_trace_reproducible.sh). |
| `outside.blast_db_dir` | path |  |  | Folder of the whole-genome BLAST databases used by the trace (made when absent, kept for reruns; several GB). Default: <out_dir>/outside/blastdb. |
| `outside.reads` | map -> list |  |  | Genome code -> the animal's long-read files (BAM or FASTA). Codes with the same list (two haplotypes of one animal) share one read set. Given: junctions and control points are checked for reads crossing them, and traced copies with single-copy windows on both sides for reads spanning them. |
| `outside.control_points` | int |  | `7` | Junction read check: control points per assembly (catalogue loci >= 20 kb without a junction, a random position >= 5 kb inside). |
| `outside.control_seed` | int |  | `7` | Seed (Python random) of the control points. |
| `outside.repeat_sample_reads` | int |  | `50000` | Copy read check: fishing words seen at least repeat_min_count times in this many reads of the first animal are repeats and are dropped (0 = keep every word). |
| `outside.repeat_min_count` | int |  | `5` | See repeat_sample_reads. |
| `manual_loci` | path |  |  | Optional BED of hand-added loci (L541 in the Darevskia catalogue): chrom start end `<genome>|...` [score strand family]; col 4 must start with a genome code, col 7 (optional) names the family, else the best-scoring family is used. Entries are tagged MANUAL in provenance and listed in the manifest. |
| `tools` | map -> path |  |  | Optional executable overrides: tool name -> path. The special key `bin_dir` is a directory searched before PATH for every tool. |
| `viewer.title` | str |  |  | Page title. |
| `viewer.species_names` | map -> str |  |  | Code -> display name. Keys must exist in `genomes`. |
