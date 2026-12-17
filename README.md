# Virome-Suite

[![CI & Coverage Gate](https://github.com/molecularplantpathology/Virome-Suite/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/molecularplantpathology/Virome-Suite/actions/workflows/ci.yml)
[![PyPI - virome-suite](https://img.shields.io/pypi/v/virome-suite.svg?label=virome-suite&color=blue)](https://pypi.org/project/virome-suite/)
[![PyPI - viro-drift](https://img.shields.io/pypi/v/viro-drift.svg?label=viro-drift&color=blue)](https://pypi.org/project/viro-drift/)
[![PyPI - viral-genome-tools](https://img.shields.io/pypi/v/viral-genome-tools.svg?label=viral-genome-tools&color=blue)](https://pypi.org/project/viral-genome-tools/)
[![PyPI - quasispecies-profiler](https://img.shields.io/pypi/v/quasispecies-profiler.svg?label=quasispecies-profiler&color=blue)](https://pypi.org/project/quasispecies-profiler/)
[![PyPI - viralbio-reporting](https://img.shields.io/pypi/v/viralbio-reporting.svg?label=viralbio-reporting&color=blue)](https://pypi.org/project/viralbio-reporting/)
[![PyPI - viro-networks](https://img.shields.io/pypi/v/viro-networks.svg?label=viro-networks&color=blue)](https://pypi.org/project/viro-networks/)
[![Python 3.10+](https://img.shields.io/badge/python-3.10--3.14-blue.svg)](https://www.python.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)

**An easy-to-use, modular Python toolkit that turns raw sequencing reads across multiple samples and replicates into complete, curated circular and linear viral genomes, filtered intra-host variants, ready-to-submit GenBank files, and co-infection networks.**

Developed at the **Molecular Plant Pathology Lab, ICAR-Indian Sugarcane Research Institute**.

<p align="center">
  <img src="docs/assets/fig1_pipeline_overview.svg" alt="Virome-Suite End-to-End Architecture" width="100%"/>
</p>

---

## What Virome-Suite Solves — At a Glance

Standard assembly and variant workflows treat all contigs as flat lines from isolated libraries. **Virome-Suite** is split into **5 standalone `pip`-installable tools** (plus **1 master cohort runner**) that automatically fix the five most common data bottlenecks in viral metagenomics and metatranscriptomics:

<p align="center">
  <img src="docs/assets/fig2_five_problems_solved.svg" alt="Five Problems Solved by Virome-Suite" width="100%"/>
</p>

| Tool (`pip` Package) | Plain-Language Role | What Problem It Fixes | Detailed Guide |
| :--- | :--- | :--- | :---: |
| **[`viro-drift`](https://pypi.org/project/viro-drift/)** | **Hidden-Virus Magnet** | Rescues mutated/divergent viruses (up to 35% diverged) buried in 95%–99% host plant/tissue reads using conserved 6-frame enzyme baits (`RdRp`, `RT`, `Rep`). | [Manual](packages/viro_drift/README.md) |
| **[`viral-genome-tools`](https://pypi.org/project/viral-genome-tools/)** | **Circle Trimmer & Router** | Trims stretched $1.1\times\text{--}3.0\times$ circular concatemers (such as *Caulimoviridae*, *Geminiviridae*, *Circoviridae*, *Nanoviridae*, or any novel circular virus) to exact **`1.0x`** monomers, sets Position 1, protects linear terminal-repeat (TIR) viruses, and flags host-integrated EVEs. | [Manual](packages/viral_genome_tools/README.md) |
| **[`quasispecies-profiler`](https://pypi.org/project/quasispecies-profiler/)** | **Lab Smudge Filter** | Compares sequencing replicates (`Rep1`, `Rep2`, `Rep3`, ...) with a Beta-Binomial model to reject single-replicate PCR copy jackpots while calling true low-frequency mutations ($\ge 0.5\%$). | [Manual](packages/quasispecies_profiler/README.md) |
| **[`viralbio-reporting`](https://pypi.org/project/viralbio-reporting/)** | **Seam-Reader & Submitter** | Virtually stitches circular genomes (`Seq + Seq`) so genes crossing the closing seam are never chopped in half, outputting validated 5-column NCBI GenBank `.tbl`/`.fsa` files. | [Manual](packages/viralbio_reporting/README.md) |
| **[`viro-networks`](https://pypi.org/project/viro-networks/)** | **Co-Infection Mapper** | Corrects relative-percentage distortion across multi-sample cohorts ($N \ge 5$) to map stable co-infections, fit Sloan neutral drift curves, and rank hub viruses. | [Manual](packages/viro_networks/README.md) |
| **[`virome-suite`](https://pypi.org/project/virome-suite/)** | **Master Cohort Runner** | Connects all 5 tools above into a single branching workflow for single samples (`run`) or multi-sample, multi-replicate cohorts (`run-cohort`). | Root Guide |

---

## Quick Start in 3 Steps

### Step 1 — Install

```bash
# Install the full suite (or install any individual package above standalone)
pip install virome-suite

# Check your Python environment and optional external tools
virome-suite check-env
```

<details>
<summary><b>Optional: Install external bioinformatics binaries via Conda (Bowtie2, SPAdes, DIAMOND, table2asn)</b></summary>

All 6 packages work out-of-the-box in pure Python mode. To enable external high-throughput aligners/assemblers:

```bash
git clone https://github.com/molecularplantpathology/Virome-Suite.git
cd Virome-Suite
conda env create -f environment.yml
conda activate virome_suite
virome-suite check-env
```
</details>

---

### Step 2 — Run a Multi-Sample & Multi-Replicate Study Cohort (`run-cohort`)

Real experiments usually involve **multiple samples**, each sequenced across **replicates**. List your files in a simple tab-separated `study_samplesheet.tsv`:

```tsv
sample_id	replicate_id	r1_path	r2_path	group
Sample_01	Rep1	fastq/S01_rep1_R1.fq	fastq/S01_rep1_R2.fq	Symptomatic
Sample_01	Rep2	fastq/S01_rep2_R1.fq	fastq/S01_rep2_R2.fq	Symptomatic
Sample_01	Rep3	fastq/S01_rep3_R1.fq	fastq/S01_rep3_R2.fq	Symptomatic
Sample_02	Rep1	fastq/S02_rep1_R1.fq	fastq/S02_rep1_R2.fq	Symptomatic
Sample_03	Rep1	fastq/S03_rep1_R1.fq	fastq/S03_rep1_R2.fq	Asymptomatic
...
```

Then run the entire cohort with a single command:

```bash
virome-suite run-cohort \
  --samplesheet study_samplesheet.tsv \
  --seeds tests/fixtures/core_viral_seeds.faa \
  --host host_reference.fasta \
  --replicate-type technical \
  --output cohort_results/
```

`run-cohort` automatically assembles/curates each sample, calls replicate-verified mutations wherever $M \ge 2$ replicates exist, builds the cross-sample abundance table (`cohort_abundance_counts.tsv`), and infers the cohort co-infection network when $N \ge 5$ samples.

<details>
<summary><b>Click to view the generated cohort output folder structure & CLI flags</b></summary>

```text
cohort_results/
├── cohort_summary.json                        # Master execution report across all N samples
├── cohort_provenance.json                     # SHA-256 hash-chained audit trail
├── samples/<Sample_ID>/
│   ├── 01_viro_drift/                         # Assembled candidate contigs
│   ├── 02_genome_curation/                    # Exact 1.0x monomers & E_junction TSV report
│   ├── 03_annotation_genbank/                 # Seam-spanning NCBI .tbl, .fsa & validation JSON
│   └── 04_quasispecies_variants/              # Multi-replicate allele counts & filtered iSNVs
├── 04_cohort_matrices/
│   ├── cohort_viral_catalog.fasta             # Non-redundant curated viral catalog
│   ├── cohort_abundance_counts.tsv            # Cross-sample count matrix (N samples x P taxa)
│   └── cohort_metadata.tsv                    # Sample groups & replicate counts
└── 05_cohort_ecological_networks/
    ├── consensus_edges.tsv                    # Bootstrap-stabilized co-occurrence edges
    ├── sloan_neutral_fit.tsv                  # Sloan Neutral Model fit & 95% Wilson bands
    └── topological_hub_candidates.tsv         # Degree & Brandes betweenness hub rankings
```
</details>

---

### Step 3 — Try a 30-Second Demo Right Now (Included Test Fixtures)

After cloning the repository, you can test the pipeline immediately using the built-in multi-virus fixtures in [`tests/fixtures/`](tests/fixtures/):

```bash
virome-suite run \
  --r1 tests/fixtures/concatemer_test_panel.fasta \
  --replicates tests/fixtures/replicate_variants_fixture.tsv \
  --counts tests/fixtures/virome_cohort_counts.tsv \
  --output demo_output/
```

<details>
<summary><b>Click to expand standalone commands for each of the 5 individual tools & exit codes</b></summary>

```bash
# 1. Rescue divergent viral reads & micro-assemble
viro-drift run --r1 R1.fq --r2 R2.fq --seeds tests/fixtures/core_viral_seeds.faa -o out_drift/

# 2. Trim circular concatemers to 1.0x, rotate to Position 1, & score circularity
viral-genome-tools curate --assembly tests/fixtures/concatemer_test_panel.fasta -o out_curated/

# 3. Call replicate-verified intra-host variants (filtering PCR jackpots)
quasispecies-profiler call --manifest tests/fixtures/replicate_variants_fixture.tsv -o out_variants/

# 4. Annotate seam-crossing circular/linear ORFs & build NCBI GenBank submission files
viralbio-reporting annotate --fasta tests/fixtures/proven_circular_monomers.fasta --topology circular -o out_ncbi/

# 5. Infer CLR consensus co-infection network & Sloan neutral drift curve
viro-networks infer --counts tests/fixtures/virome_cohort_counts.tsv -o out_network/
```

**Standardized CLI Exit Codes (Snakemake / Nextflow Ready):**
* `0`: Success (including clean negative controls with zero viral candidates)
* `2`: Invalid input path or malformed FASTA/FASTQ/TSV schema
* `3`: Optional external binary (`diamond`, `hmmsearch`) requested when not in `PATH`
* `4`: Safe statistical abstention (e.g., cohort size $N < 5$ samples in `viro-networks`)
</details>

---

## Validated Empirical Benchmarks on Public NCBI RefSeq & SRA Data (`v1.0.0`)

**Virome-Suite `v1.0.0`** was benchmarked head-to-head against established bioinformatics tools (`MEGAHIT`, `metaSPAdes`, `SPAdes`, `LoFreq`, `iVar`, `FreeBayes`, `Prokka`, `FastSpar`, and official NCBI `table2asn`) exclusively on public data: **33 NCBI RefSeq viral genomes** and **24 real wet-lab NCBI SRA libraries** (`PRJNA777477`, `PRJNA658475`, `PRJNA1230398`, `PRJNA681574`, `PRJNA768633`, `PRJNA1191642`). All six Choice-B packages also pass **60 automated unit & regression tests (`86.6%–94.5%` per-package statement coverage)** across Ubuntu and Windows in CI.

<p align="center">
  <img src="docs/assets/fig3_benchmark_performance.svg" alt="Empirical Head-to-Head Benchmarks of Virome-Suite v1.0.0 on Public NCBI RefSeq and SRA Data" width="100%"/>
</p>

| Benchmark | Public Dataset & Comparison | Virome-Suite `v1.0.0` | Established Comparator(s) | Key Finding |
| :--- | :--- | :---: | :---: | :--- |
| **BM-0 (`Packaging`)** | Clean-room PyPI install (5 standalone + 1 combined venv) | **6/6 PASS** (`0` sibling leakage, `0.16–1.47 s` CLI) | `pip` / `venv` | Verified dependency-isolated Choice-B packaging |
| **BM-4 (`viralbio-reporting`)** | **160 real circular rotations** (16 RefSeq × 10 cuts) + NCBI `table2asn` | **100.0% (160/160)** rot-invariance; **93.8%** CDS recall; **0/160** fatal errors | Prokka: `15.6%` rot-invariance, `48.9%` recall | **Primary differentiator** — eliminates circular seam splitting |
| **BM-3 (`quasispecies-profiler`)** | Spiked SCBV + PCR jackpots & real clonal `PRJNA681574` (equal 3-rep) | **100% sens / 0% FDR** (`2.1 s`); **40** clonal FPs (`109 MB`) | LoFreq `45` (`2,403 s`), iVar `59` (`1,031 MB`), FreeBayes `263` (`5,628 MB`) | **Primary differentiator** — one-step replicate Beta-Binomial caller |
| **BM-2 (`viral-genome-tools`)** | 48 stretched concatemers (`1.2x–2.4x` + 2 bp indel), 16 circular, 8 linear TIRs | **48/48 (`0.00 bp`)** exact; **16/16** circular; **0/8** false circular (`100%` spec.) | Raw SPAdes stretches circular contigs; `v0.1.0` had `2 bp` error & `5/8` TIR FPs | Exact monomerization + SPAdes-clipped linear-TIR protection |
| **BM-1 (`viro-drift`)** | Divergent rescue (`5–35%`) + 6 real 250k-pair SRA libraries | Real SRA RAM **1.38–2.19 GB** (`~12x`↓ vs `v0.1.0`); off-target **6–474** (`>98%`↓) | metaSPAdes / MEGAHIT still lead unmasked & `3x` low-depth breadth | Laptop-scale protein-seeded front-end (best w/ `--host` or `--assembler megahit`) |
| **BM-5 (`viro-networks`)** | 20-seed compositional closure + 12-sample real crop cohort | AUPRC **0.752**; real jackknife **0.718** (`+37%` vs `v0.1.0`) + Sloan model | FastSpar: `0.755` AUPRC / `0.790` jackknife; Pearson: `0.516` AUPRC | FastSpar parity + integrated neutral drift & hub perturbation |
| **BM-6 (`virome-suite`)** | End-to-end 8-sample field cassava cohort (`PRJNA768633`) | **35–306** curated contigs/sample; honest `no_network_inferred` (UCBSV mono-infection) | `v0.1.0`: `4,381–10,848` contigs/sample | `97–99%` clutter drop + biologically valid abstention |

<details>
<summary><b>Click to run the 60-test verification suite locally</b></summary>

```bash
# Run the full 60-test unit, AST-isolation & empirical regression suite
python -m pytest tests/unit -v

# Re-execute deterministic CI in-silico smoke checks
python benchmarks/run_benchmarks.py
```
</details>

---

## Citation & Maintainer

If you use **Virome-Suite** or any of its standalone packages in your research, please cite [`CITATION.cff`](CITATION.cff):

* **Maintainer:** Dr. Shweta Singh (`shwetabac@gmail.com`)
* **Affiliation:** Molecular Plant Pathology Lab, ICAR-Indian Sugarcane Research Institute
* **Repository:** [https://github.com/molecularplantpathology/Virome-Suite](https://github.com/molecularplantpathology/Virome-Suite)
* **License:** MIT ([`LICENSE`](LICENSE))
