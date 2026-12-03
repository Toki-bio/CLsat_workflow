# CLsat copies outside the arrays that resemble the *Lacerta agilis* 147-bp unit (deposited data of the CLsat manuscript)

Four of the CLsat copies found outside the arrays (workflow stage 22), all from the *D. mixta* lineage, are closer to
the 147-bp satellite unit of *L. agilis* (82–86% identity) than to the CLsat3.2 consensus (64–73%). They represent two
different sequences. This folder holds their alignment with both candidates.

## File
`agilis_like_copies_vs_candidates.aln.fa`: MAFFT L-INS-i alignment, 39 rows, 158 columns. Every row starts at
position 1 of the CLsat3.2 consensus (frame AAAGAAG).

- `CLsat3.2_consensus`, `CLsat3.1_consensus`: the sub-subfamily consensuses of the final catalogue.
- `Lagilis_<start>-<end>_mNN`: the 23 full monomers of the two *L. agilis* 147-bp arrays on chromosome W,
  NC_046330.1:466006-467827 (11 monomers) and 479892-481857 (12 monomers), assembly GCF_009819535.1 (rLacAgi1.pri),
  each re-cut at CLsat3.2 position 1.
- `<copy>_mNN_<aligned>of146_<pid>pct`: monomers of the four stage-22 copies, Smix00002, Smix00015, Smix00021
  (*D. mixta*) and Sarmm00006 (*D. armeniaca*, *D. mixta*-derived haplotype), upper case. The name gives the aligned
  length and identity to the CLsat3.2 consensus.
- `<copy>_left_flank_N`, `<copy>_right_flank_N`: repeat units next to the copy (lower case). They were kept only when
  they are units of the same repeat (at least 65% to an *L. agilis* monomer or to CLsat3.2); all kept ones are 81–82%.

Smix00015, Smix00021 and Sarmm00006 are one sequence: over 837 bp including three flank units on each side,
Smix00015 and Smix00021 differ at 2 positions and Sarmm00006 equals Smix00021. Smix00002 is a different sequence.

## Identity measure
Each copy monomer was aligned locally (match 2, mismatch −2, gap open −16, extend −3) against the other sequence
written twice, so that any start point aligns, on the better strand, with at least 100 aligned columns.

Scripts and outputs: github.com/Toki-bio/CLsat-viewer, folder
`revision_panel/tandem_check_2026-12-03/agilis_like/` (commit 57759c8): `build_in.py` (rows), `keep.py` (flank units),
`agilis23.py` / `agilis23.out` (identities).
