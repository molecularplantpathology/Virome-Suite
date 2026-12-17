"""Regression tests for empirical benchmark findings from Viro_pl workstation validation."""

from __future__ import annotations

import gzip
import json
import pathlib
import random

import numpy as np

from orchestrator.runner import execute_end_to_end_pipeline
from viral_genome_tools.cli import main as vgt_main
from viral_genome_tools.junction_scorer import profile_reads_across_seam
from viral_genome_tools.landmark_rotator import rotate_to_landmark
from viral_genome_tools.monomer_curator import (
    detect_terminal_inverted_repeat,
    revcomp as vgt_revcomp,
    trim_concatemer_to_monomer,
)
from viro_drift.cli import main as viro_drift_main
from viro_drift.micro_assembler import assemble_viral_contigs
from viro_drift.recruitment import iterative_recruit_reads
from viro_drift.translation_bait import ReducedAlphabetSeedIndex, mask_low_complexity_nt
from viro_networks.clr_consensus import (
    clr_transform,
    compute_shrinkage_partial_corr,
    compute_sparcc_matrix,
    infer_consensus_network,
)


def test_reg_vgt_clipped_palindromic_tir_veto_and_no_premature_rotation(tmp_path: pathlib.Path) -> None:
    """Clipped palindromic ITR linear genomes trigger TIR veto, and non-TIR linear genomes are never rotated before scoring."""
    rng = random.Random(20261210)
    # 1. Palindromic hairpin ITR (modeled on AAV2/AAV3) with 25 bp clipped off each end by assembler
    half_arm = "".join(rng.choices("ACGT", k=65))
    pal_itr = half_arm + vgt_revcomp(half_arm)  # 130 bp self-palindromic arm
    body = "".join(rng.choices("ACGT", k=4200))
    raw_aav = pal_itr + body + vgt_revcomp(pal_itr)
    clipped_aav = raw_aav[25:-25]
    assert detect_terminal_inverted_repeat(raw_aav) is True
    assert detect_terminal_inverted_repeat(clipped_aav) is True
    trim_aav = trim_concatemer_to_monomer(clipped_aav)
    assert trim_aav.has_terminal_inverted_repeat is True
    assert trim_aav.was_trimmed is False

    # 2. Non-TIR linear genome (modeled on phi29 / clipped B19) with an internal ORF and 30x linear paired reads:
    # must NOT rotate to internal ORF and falsely call circular_candidate!
    orf = "ATG" + ("GCTGAT" * 100) + "TAA"
    linear_genome = "".join(rng.choices("ACGT", k=1400)) + orf + "".join(rng.choices("ACGT", k=1400))
    r1_lines, r2_lines = [], []
    for i in range(600):
        st = rng.randint(0, len(linear_genome) - 360)
        r1 = linear_genome[st : st + 150]
        r2 = vgt_revcomp(linear_genome[st + 200 : st + 350])
        r1_lines.append(f"@lin_{i}/1\n{r1}\n+\n{'I'*150}\n")
        r2_lines.append(f"@lin_{i}/2\n{r2}\n+\n{'I'*150}\n")

    asm_fa = tmp_path / "lin.fasta"
    asm_fa.write_text(f">Linear_NoTIR\n{linear_genome}\n", encoding="utf-8")
    r1_gz = tmp_path / "lin_R1.fastq.gz"
    r2_gz = tmp_path / "lin_R2.fastq.gz"
    with gzip.open(r1_gz, "wt", encoding="utf-8") as f1:
        f1.write("".join(r1_lines))
    with gzip.open(r2_gz, "wt", encoding="utf-8") as f2:
        f2.write("".join(r2_lines))

    out_d = tmp_path / "lin_cur"
    assert vgt_main(["curate", "--assembly", str(asm_fa), "--r1", str(r1_gz), "--r2", str(r2_gz), "-o", str(out_d)]) == 0
    rec = json.loads((out_d / "curation_summary.json").read_text(encoding="utf-8"))["records"][0]
    assert rec["topology_decision"] != "circular_candidate"
    assert float(rec["e_junction_score"]) < 20.0
    assert rec["orientation_mode"] == "linear_unmodified"
    assert rec["raw_sha256"] == rec["curated_sha256"]


def test_reg_vgt_canonical_nonanucleotides_and_spanning_pairs() -> None:
    """PCV2 (AAGTATTAC), BBTV (TATTATTAC), and SsHADV-1 (TAATATTAT) rotate cleanly and spanning pairs are counted."""
    rng = random.Random(77)
    base = "".join(rng.choices("ACGT", k=1600))
    for motif, expected_family in (
        ("AAGTATTAC", "Circoviridae"),
        ("TATTATTAC", "Nanoviridae"),
        ("TAATATTAT", "Genomoviridae"),
    ):
        seq = base[:700] + motif + base[700:]
        rot = rotate_to_landmark(seq)
        assert rot.rotated_seq.startswith(motif)
        assert rot.matched_family == expected_family
        assert rot.landmark_score == 1.0

    # Verify circular spanning pairs (one mate near 3' end, one mate near 5' start) are detected by profile_reads_across_seam
    circ = "".join(rng.choices("ACGT", k=1800))
    doubled = circ + circ
    pairs = []
    for i, pos in enumerate(range(1480, 1790, 20)):
        r1 = doubled[pos : pos + 120]
        r2 = vgt_revcomp(doubled[pos + 220 : pos + 340])
        pairs.append((f"span_{i}", r1, r2))
    ev = profile_reads_across_seam(circ, pairs)
    assert ev.n_spanning_pairs >= 5


def test_reg_viro_drift_streaming_recruitment_and_bubble_collapse(tmp_path: pathlib.Path) -> None:
    """Streaming recruitment handles >5000 background reads with stride scan, rejects random host noise, and collapses 1-SNP bubbles."""
    rng = random.Random(9001)
    # 1. Verify low-complexity fast O(n) masker matches expected masking
    assert mask_low_complexity_nt("A" * 40 + "ACGTACGTACGTACGTACGTACGTACGT" + "T" * 40).startswith("N" * 40)

    # 2. Verify flank-verified baiting rejects random unrelated reads against synthetic seeds
    seeds = {f"Seed_{i}": "".join(rng.choices("ACDEFGHIKLMNPQRSTVWY", k=250)) for i in range(10)}
    idx = ReducedAlphabetSeedIndex(seeds)
    random_hits = sum(
        1 for _ in range(500) if idx.match_read("".join(rng.choices("ACGT", k=150))) is not None
    )
    assert random_hits <= 2

    # 3. Verify streaming recruitment recruits tiling viral reads out of 6,000 background reads without building kmer_to_rids
    viral = "".join(rng.choices("ACGT", k=700))
    pairs = []
    for i in range(6000):
        pairs.append((f"bg_{i}", "".join(rng.choices("ACGT", k=100)), "".join(rng.choices("ACGT", k=100))))
    for idx_v, pos in enumerate(range(0, 500, 30)):
        pairs.append((f"v_{idx_v}", viral[pos : pos + 100], viral[pos + 80 : pos + 180]))
    res = iterative_recruit_reads(pairs, initial_seed_ids={"v_0"}, max_rounds=5)
    rec_ids = {p[0] for p in res.recruited_pairs}
    assert sum(1 for r in rec_ids if r.startswith("v_")) >= 10
    assert sum(1 for r in rec_ids if r.startswith("bg_")) == 0

    # 4. Verify 1-SNP low-coverage error bubble collapses cleanly into single dominant contig
    main_seq = "".join(rng.choices("ACGT", k=500))
    mut_seq = main_seq[:250] + ("A" if main_seq[250] != "A" else "G") + main_seq[251:]
    bubble_reads = []
    for rep in range(8):
        for pos in range(0, 380, 20):
            bubble_reads.append((f"m_{rep}_{pos}", main_seq[pos : pos + 120], None))
    for pos in range(150, 300, 20):
        bubble_reads.append((f"e_{pos}", mut_seq[pos : pos + 120], None))
    contigs = assemble_viral_contigs(bubble_reads, k_values=(31,), min_contig_len=200)
    assert len(contigs) >= 1
    assert len(contigs[0].sequence) >= 480

    # 5. Verify viro-drift CLI accepts .fastq.gz cleanly
    r1_gz = tmp_path / "neg.fastq.gz"
    with gzip.open(r1_gz, "wt", encoding="utf-8") as fh:
        for i in range(15):
            fh.write(f"@r{i}\n{''.join(rng.choices('ACGT', k=100))}\n+\n{'I'*100}\n")
    seed_fa = tmp_path / "seeds.faa"
    seed_fa.write_text(">S1\nMDDILVYSPGSKAIKDRLFEQVWTHNCG\n", encoding="utf-8")
    assert viro_drift_main(["run", "--r1", str(r1_gz), "--seeds", str(seed_fa), "-o", str(tmp_path / "vd_gz")]) == 0


def test_reg_viro_networks_iterative_sparcc_and_orchestrator_cap(tmp_path: pathlib.Path) -> None:
    """Iterative SparCC + Schafer-Strimmer shrinkage avoids +-1 saturation, and orchestrator caps micro-contig annotation."""
    rng = np.random.default_rng(123)
    # 12-sample, 6-taxa cohort with 1 strong co-occurring pair
    latent = rng.normal(0, 1, size=(12, 6))
    latent[:, 1] = 0.85 * latent[:, 0] + 0.35 * rng.normal(0, 1, size=12)
    counts = np.round(np.exp(4.0 + latent) * 10.0)
    sp = compute_sparcc_matrix(counts)
    om = compute_shrinkage_partial_corr(clr_transform(counts))
    assert np.all(np.isfinite(sp)) and np.all(np.isfinite(om))
    assert sp[0, 1] > 0.5
    edges, _ = infer_consensus_network(counts, [f"T{i}" for i in range(6)], n_boot=60, stability_threshold=0.70)
    assert any({e.taxon_a, e.taxon_b} == {"T0", "T1"} for e in edges)

    # Orchestrator filters <500 bp micro-contigs and respects max_annotated_contigs cap
    fa = tmp_path / "many.fasta"
    rr = random.Random(5)
    recs = [f">short_{i}\n{''.join(rr.choices('ACGT', k=250))}\n" for i in range(20)]
    recs += [f">long_{i}\n{''.join(rr.choices('ACGT', k=900))}\n" for i in range(5)]
    fa.write_text("".join(recs), encoding="utf-8")
    summary = execute_end_to_end_pipeline(
        r1_path=fa,
        output_dir=tmp_path / "orch_cap",
        min_annotate_len=500,
        max_annotated_contigs=3,
    )
    assert summary["stages"]["annotated_genomes"] == 3
    assert summary["stages"]["skipped_short_or_excess_contigs"] == 22
