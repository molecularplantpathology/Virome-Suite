# Changelog

All notable changes to **Virome-Suite** (`virome-suite`, `viro-drift`, `viral-genome-tools`, `quasispecies-profiler`, `viralbio-reporting`, and `viro-networks`) are documented here.

## [1.0.0] — 2026-12-17 (Standard Production Release)

Empirically hardened release validated across 33 public NCBI RefSeq viral genomes and 24 real wet-lab NCBI SRA sequencing libraries (`Viro_pl` benchmark suite, 60/60 automated tests, 86.6%–94.5% per-package coverage).

### Highlights & Fixes Since `0.1.0`
- **`viral-genome-tools`:**
  - Fixed premature contig rotation bug in `cli.py` (seam read support is now profiled on the unrotated monomer *before* landmark rotation; non-circular linear contigs remain unrotated).
  - Added subterminal/assembler-clipped 15-mer ITR hairpin detector in `monomer_curator.py` alongside exact offset-0 TIR checks (`0/8` false circular calls on SPAdes-clipped linear TIR controls, down from `5/8` in `v0.1.0`).
  - Expanded ICTV circular origin landmark registry (`AAGTATTAC` Circoviridae/PCV2, `TATTATTAC` Nanoviridae/BBTV, `TAATATTAT` Genomoviridae/SsHADV-1).
  - Fixed circular spanning-pair coordinate accounting and added split-anchor seam gap tolerance in `junction_scorer.py` (`48/48` exact `0.00 bp` concatemers; `16/16` circular recall).
  - Added transparent `.fastq.gz` input support.
- **`viro-drift`:**
  - Replaced upfront full-metagenome inverted k-mer indexing (`6.6–24.7 GB` RAM on 250k SRA pairs) with streaming frontier oriented k-mer recruitment and per-k-mer repeat saturation (`max_kmer_fanout = 400`, `max_recruited_pairs = 50000`), cutting peak real-SRA memory ~12× to `1.38–2.19 GB`.
  - Added embedded pure-Python BLOSUM62 local diagonal homology gating (`score >= 42`, `exact_aa >= 7`), C-speed `str.translate` reduced alphabet, and $O(n)$ low-complexity masking, cutting real-SRA off-target contigs by `>98%` (`1,945–35,854` → `11–307`).
  - Added multi-step tip pruning, single-nucleotide bubble collapsing, $O(N)$ anchor-indexed deduplication, `--min-contig-len 250`, `.fastq.gz` input support, and optional external assembler handoff (`--assembler internal|megahit|spades|auto`).
- **`viro-networks`:**
  - Upgraded to Friedman & Alm (2012) iterative-exclusion SparCC + Schäfer & Strimmer (2005) optimal analytical correlation shrinkage and bootstrap-first edge eligibility, raising 20-seed compositional AUPRC (`0.714 → 0.752`, matching FastSpar `0.755`) and real 12-sample crop-cohort jackknife stability (`0.523 → 0.718`, `+37%`).
- **`viralbio-reporting`:**
  - Verified **100.0% (160/160)** circular rotation invariance across all 16 RefSeq circular species (`93.8%` canonical CDS recall vs. Prokka `48.9%`) and **0/160** fatal NCBI `table2asn -V vb` validation errors.
- **`quasispecies-profiler`:**
  - Verified **100% sensitivity / 0% FDR** on spiked SCBV + PCR jackpots (`2.1 s`, `92 MB` RAM) and lowest pure-clonal false positives (`40` at `109 MB`) on real `PRJNA681574` replicates.
- **`virome-suite` (`orchestrator`):**
  - Added `min_annotate_len = 500` and circular-first `max_annotated_contigs = 50` cap plus `.fastq.gz` input support, preventing annotation file explosions on unfiltered metagenomes (`4,381–10,848` → `35–306` curated contigs/sample on `PRJNA768633`).
- **Testing & Packaging:**
  - Added `tests/unit/test_empirical_benchmark_regressions.py` (60/60 automated tests passing, strict Choice-B AST isolation verified).

## [0.1.0] — 2026-11-25
- Initial modular Choice-B PyPI release of all six packages (`viro-drift`, `viral-genome-tools`, `quasispecies-profiler`, `viralbio-reporting`, `viro-networks`, `virome-suite`).
