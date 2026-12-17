"""CLI Entrypoint and Pipeline Runner for Package 1: `viro-drift`."""

from __future__ import annotations

import argparse
import gzip
import json
import pathlib
import shutil
import subprocess
import sys
from typing import Dict, List, Optional, Tuple

from Bio import SeqIO

from viro_drift import __version__
from viro_drift.host_partition import build_host_kmer_index, partition_host_reads
from viro_drift.micro_assembler import AssembledContig, assemble_viral_contigs
from viro_drift.recruitment import iterative_recruit_reads
from viro_drift.translation_bait import bait_reads_with_seeds, check_external_bait_tool


def _open_seq_file(path: pathlib.Path):
    if path.suffix.lower() == ".gz":
        return gzip.open(str(path), "rt", encoding="utf-8")
    return path.open("r", encoding="utf-8")


def _detect_seq_format(path: pathlib.Path) -> str:
    name = path.name.lower()
    if name.endswith((".fq", ".fastq", ".fq.gz", ".fastq.gz")):
        return "fastq"
    with _open_seq_file(path) as f:
        first = f.readline().strip()
    return "fastq" if first.startswith("@") else "fasta"


def _load_read_pairs(
    r1_path: pathlib.Path,
    r2_path: Optional[pathlib.Path] = None,
) -> List[Tuple[str, str, Optional[str]]]:
    fmt1 = _detect_seq_format(r1_path)
    with _open_seq_file(r1_path) as h1:
        recs1 = list(SeqIO.parse(h1, fmt1))
    if r2_path is None:
        return [(r.id.split("/")[0], str(r.seq), None) for r in recs1]
    fmt2 = _detect_seq_format(r2_path)
    with _open_seq_file(r2_path) as h2:
        recs2 = list(SeqIO.parse(h2, fmt2))
    if len(recs1) != len(recs2):
        raise ValueError(f"Mismatched paired read counts: R1={len(recs1)}, R2={len(recs2)}")
    return [
        (a.id.split("/")[0], str(a.seq), str(b.seq))
        for a, b in zip(recs1, recs2)
    ]


def _assemble_with_external(
    recruited_pairs: List[Tuple[str, str, Optional[str]]],
    work_dir: pathlib.Path,
    assembler: str,
    min_contig_len: int,
) -> Tuple[List[AssembledContig], str]:
    """Optional external MEGAHIT/SPAdes assembly handoff on recruited viral read pairs."""
    if not recruited_pairs:
        return [], "internal"

    chosen = assembler
    if assembler == "auto":
        if shutil.which("megahit"):
            chosen = "megahit"
        elif shutil.which("spades.py"):
            chosen = "spades"
        else:
            return [], "internal"

    has_r2 = all(p[2] is not None for p in recruited_pairs)
    r1_fa = work_dir / "recruited_r1.fasta"
    r2_fa = work_dir / "recruited_r2.fasta"
    with r1_fa.open("w", encoding="utf-8") as f1:
        for rid, s1, _ in recruited_pairs:
            f1.write(f">{rid}/1\n{s1}\n")
    if has_r2:
        with r2_fa.open("w", encoding="utf-8") as f2:
            for rid, _, s2 in recruited_pairs:
                f2.write(f">{rid}/2\n{s2}\n")

    ext_fa: Optional[pathlib.Path] = None
    if chosen == "megahit" and shutil.which("megahit"):
        mh_dir = work_dir / "megahit_recruited"
        if mh_dir.exists():
            shutil.rmtree(mh_dir)
        cmd = ["megahit", "--min-contig-len", str(min_contig_len), "-o", str(mh_dir)]
        cmd.extend(["-1", str(r1_fa), "-2", str(r2_fa)] if has_r2 else ["-r", str(r1_fa)])
        res = subprocess.run(cmd, capture_output=True, text=True)
        cand = mh_dir / "final.contigs.fa"
        if res.returncode == 0 and cand.exists():
            ext_fa = cand
    elif chosen == "spades" and shutil.which("spades.py"):
        sp_dir = work_dir / "spades_recruited"
        if sp_dir.exists():
            shutil.rmtree(sp_dir)
        cmd = ["spades.py", "--only-assembler", "-o", str(sp_dir)]
        cmd.extend(["-1", str(r1_fa), "-2", str(r2_fa)] if has_r2 else ["-s", str(r1_fa)])
        res = subprocess.run(cmd, capture_output=True, text=True)
        cand = sp_dir / "contigs.fasta"
        if res.returncode == 0 and cand.exists():
            ext_fa = cand

    if ext_fa is None:
        return [], "internal"

    contigs: List[AssembledContig] = []
    for idx, rec in enumerate(SeqIO.parse(str(ext_fa), "fasta"), start=1):
        seq = str(rec.seq).upper()
        if len(seq) >= min_contig_len:
            contigs.append(
                AssembledContig(
                    contig_id=f"viro_drift_{chosen}_contig_{idx:03d}",
                    sequence=seq,
                    mean_kmer_depth=0.0,
                    is_circular_cycle=False,
                )
            )
    contigs.sort(key=lambda c: -len(c.sequence))
    return contigs, chosen


def _load_fasta_dict(path: pathlib.Path) -> Dict[str, str]:
    records = list(SeqIO.parse(str(path), "fasta"))
    if not records:
        raise ValueError(f"No valid FASTA records found in {path}")
    return {r.id: str(r.seq) for r in records}


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="viro-drift",
        description="viro_drift: 6-frame translated protein-seeded viral read baiting and local micro-assembly.",
    )
    parser.add_argument("--version", action="version", version=f"viro-drift {__version__}")
    sub = parser.add_subparsers(dest="subcommand", required=True)

    run_p = sub.add_parser("run", help="Bait divergent viral reads and execute local micro-assembly.")
    run_p.add_argument("--r1", type=pathlib.Path, required=True, help="Forward reads (FASTA/FASTQ).")
    run_p.add_argument("--r2", type=pathlib.Path, required=False, help="Reverse reads (FASTA/FASTQ).")
    run_p.add_argument("--seeds", type=pathlib.Path, required=True, help="Core viral protein seeds (FAA).")
    run_p.add_argument("--host", type=pathlib.Path, required=False, help="Optional host reference FASTA for masking.")
    run_p.add_argument("--mode", choices=["kmer_seed", "diamond", "hmmer"], default="kmer_seed")
    run_p.add_argument("--max-rounds", type=int, default=5, help="Maximum iterative recruitment rounds.")
    run_p.add_argument(
        "--min-contig-len",
        type=int,
        default=250,
        help="Minimum assembled contig length in bp (default: 250).",
    )
    run_p.add_argument(
        "--min-depth",
        type=float,
        default=1.0,
        help="Minimum mean k-mer depth for emitted internal contigs (default: 1.0).",
    )
    run_p.add_argument(
        "--max-recruited-pairs",
        type=int,
        default=50000,
        help="Safety ceiling on recruited read pairs to prevent host repeat runaway (default: 50000).",
    )
    run_p.add_argument(
        "--assembler",
        choices=["internal", "megahit", "spades", "auto"],
        default="internal",
        help="Assembler for recruited viral reads: pure-Python 'internal' (default) or external 'megahit'/'spades'/'auto'.",
    )
    run_p.add_argument("-o", "--output", type=pathlib.Path, required=True, help="Output directory.")
    return parser


def main(argv: Optional[List[str]] = None) -> int:
    parser = build_parser()
    try:
        args = parser.parse_args(argv)
    except SystemExit as exc:
        return int(exc.code) if exc.code is not None else 2

    if args.subcommand == "run":
        if not args.r1.exists() or not args.seeds.exists():
            print("Error: Input reads or seed file does not exist.", file=sys.stderr)
            return 2
        if args.r2 is not None and not args.r2.exists():
            print("Error: Specified --r2 file does not exist.", file=sys.stderr)
            return 2

        if args.mode in ("diamond", "hmmer"):
            try:
                check_external_bait_tool(args.mode)
            except FileNotFoundError as exc:
                print(f"External binary missing: {exc}", file=sys.stderr)
                return 3

        try:
            read_pairs = _load_read_pairs(args.r1, args.r2)
            seeds = _load_fasta_dict(args.seeds)
            host_seqs = list(_load_fasta_dict(args.host).values()) if (args.host and args.host.exists()) else []
        except Exception as exc:
            print(f"Input validation error: {exc}", file=sys.stderr)
            return 2

        args.output.mkdir(parents=True, exist_ok=True)
        host_kmers = build_host_kmer_index(host_seqs, k=21) if host_seqs else set()
        partition = partition_host_reads(read_pairs, host_kmers, k=21)

        seed_ids, seed_hits = bait_reads_with_seeds(
            partition.viral_candidate,
            seeds=seeds,
            mode=args.mode,
            seeds_path=args.seeds,
            work_dir=args.output,
        )

        out_fasta = args.output / "assembled_contigs.fasta"
        summary_json = args.output / "viro_drift_summary.json"

        if not seed_ids:
            out_fasta.write_text("", encoding="utf-8")
            summary = {
                "status": "NO_VIRAL_CANDIDATES",
                "partition": partition.summary_counts(),
                "initial_seed_reads": 0,
                "recruited_pairs": 0,
                "assembled_contigs": 0,
            }
            summary_json.write_text(json.dumps(summary, indent=2), encoding="utf-8")
            return 0

        rec = iterative_recruit_reads(
            partition.viral_candidate,
            initial_seed_ids=seed_ids,
            host_kmer_mask=host_kmers,
            max_rounds=args.max_rounds,
            max_recruited_pairs=args.max_recruited_pairs,
        )
        assembler_used = "internal"
        contigs: List[AssembledContig] = []
        if args.assembler != "internal":
            contigs, assembler_used = _assemble_with_external(
                rec.recruited_pairs,
                work_dir=args.output,
                assembler=args.assembler,
                min_contig_len=args.min_contig_len,
            )
        if not contigs:
            assembler_used = "internal"
            contigs = assemble_viral_contigs(
                rec.recruited_pairs,
                min_contig_len=args.min_contig_len,
                min_depth=args.min_depth,
            )

        with out_fasta.open("w", encoding="utf-8") as f:
            for c in contigs:
                f.write(
                    f">{c.contig_id} length={len(c.sequence)} depth={c.mean_kmer_depth} "
                    f"circular_cycle={c.is_circular_cycle}\n{c.sequence}\n"
                )

        summary = {
            "status": "CANDIDATES_ASSEMBLED" if contigs else "SEEDS_RECRUITED_NO_CONTIG",
            "assembler_used": assembler_used,
            "partition": partition.summary_counts(),
            "initial_seed_reads": len(seed_ids),
            "matched_seed_domains": sorted(set(seed_hits.values())),
            "recruited_pairs": len(rec.recruited_pairs),
            "rounds_executed": rec.rounds_executed,
            "stop_reason": rec.stop_reason,
            "filtered_host_decoys_count": rec.filtered_host_decoys_count,
            "assembled_contigs": len(contigs),
        }
        summary_json.write_text(json.dumps(summary, indent=2), encoding="utf-8")
        return 0

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
