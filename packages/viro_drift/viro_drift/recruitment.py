"""Strand-Aware Canonical K-mer Iterative Paired Read Recruitment (`viro_drift.recruitment`)."""

from __future__ import annotations

import dataclasses
from typing import Dict, Iterable, List, Optional, Set, Tuple

from viro_drift.host_partition import canonical_kmer, revcomp
from viro_drift.translation_bait import shannon_entropy_nt


@dataclasses.dataclass
class RecruitmentResult:
    """Summary and recruited read pairs from iterative recruitment."""

    recruited_pairs: List[Tuple[str, str, Optional[str]]]
    rounds_executed: int
    stop_reason: str
    per_round_counts: List[int]
    filtered_host_decoys_count: int


def _extract_terminal_canonical_kmers(
    seq: str,
    k: int,
    host_mask: Set[str],
    min_entropy: float = 1.30,
    end_window: int = 40,
) -> Set[str]:
    """Extract canonical k-mers from 5' and 3' read ends (`P0-VD-3`)."""
    s = seq.upper()
    if len(s) < k:
        return set()
    out: Set[str] = set()
    w = min(len(s), max(k, end_window))
    regions = [s[:w], s[len(s) - w :]]
    for reg in regions:
        for i in range(0, len(reg) - k + 1):
            sub = reg[i : i + k]
            if "N" in sub:
                continue
            if shannon_entropy_nt(sub) < min_entropy:
                continue
            ck = canonical_kmer(sub)
            if ck not in host_mask:
                out.add(ck)
    return out


def _all_canonical_kmers(seq: str, k: int) -> Set[str]:
    s = seq.upper()
    if len(s) < k:
        return set()
    return {
        canonical_kmer(s[i : i + k])
        for i in range(0, len(s) - k + 1)
        if "N" not in s[i : i + k]
    }


def _is_host_decoy_pair(r1: str, r2: Optional[str], host_mask: Set[str], k: int) -> bool:
    if not host_mask:
        return False
    cks = _all_canonical_kmers(r1, k)
    if r2:
        cks |= _all_canonical_kmers(r2, k)
    if not cks:
        return False
    return (len(cks & host_mask) / float(len(cks))) > 0.20


def _find_bait_hit_kmer(seq: str, bait_oriented: Set[str], k: int, step: int) -> Optional[str]:
    s = seq.upper()
    n = len(s)
    if n < k:
        return None
    last = n - k
    for i in range(0, last + 1, step):
        sub = s[i : i + k]
        if sub in bait_oriented:
            return sub
    if step > 1 and (last % step) != 0:
        sub = s[last:]
        if sub in bait_oriented:
            return sub
    return None


def _estimate_frontier_branching(seqs: Iterable[str], k: int = 21, max_seqs: int = 2000) -> float:
    """Compute mean out-degree on k-mer prefix -> suffix transitions to guard repeat runaway."""
    adj: Dict[str, Set[str]] = {}
    km1 = k - 1
    if km1 < 5:
        return 1.0
    for idx, seq in enumerate(seqs):
        if idx >= max_seqs:
            break
        s = seq.upper()
        for i in range(0, len(s) - k + 1):
            sub = s[i : i + k]
            if "N" not in sub:
                adj.setdefault(sub[:km1], set()).add(sub[1:])
    if not adj:
        return 0.0
    return sum(len(v) for v in adj.values()) / float(len(adj))


def iterative_recruit_reads(
    all_candidate_pairs: Iterable[Tuple[str, str, Optional[str]]],
    initial_seed_ids: Set[str],
    host_kmer_mask: Optional[Set[str]] = None,
    k_nt: int = 21,
    max_rounds: int = 5,
    min_growth_rate: float = 0.01,
    max_branching_degree: float = 4.0,
    max_recruited_pairs: int = 50000,
    max_kmer_fanout: int = 400,
) -> RecruitmentResult:
    """Iteratively recruit paired mates and strand-aware overlapping reads via streaming frontier scan (`P0-VD-3`).

    Eliminates upfront full-metagenome k-mer inversion (`O(N_reads * L)` RAM -> `O(|frontier|)` RAM)
    by indexing only active frontier bait k-mers (both orientations), auto-muting high-copy repeat k-mers
    (`max_kmer_fanout`), and streaming unrecruited pairs.
    """
    host_mask = host_kmer_mask or set()

    if not initial_seed_ids:
        return RecruitmentResult(
            recruited_pairs=[],
            rounds_executed=0,
            stop_reason="NO_SEED_READS",
            per_round_counts=[],
            filtered_host_decoys_count=0,
        )

    recruited_map: Dict[str, Tuple[str, str, Optional[str]]] = {}
    unrecruited: List[Tuple[str, str, Optional[str]]] = []
    filtered_decoys = 0

    for rid, r1, r2 in all_candidate_pairs:
        if rid in initial_seed_ids:
            if _is_host_decoy_pair(r1, r2, host_mask, k_nt):
                filtered_decoys += 1
            else:
                recruited_map[rid] = (rid, r1, r2)
        else:
            unrecruited.append((rid, r1, r2))

    if not recruited_map:
        return RecruitmentResult(
            recruited_pairs=[],
            rounds_executed=0,
            stop_reason="ALL_SEEDS_FILTERED_AS_HOST_DECOYS",
            per_round_counts=[],
            filtered_host_decoys_count=filtered_decoys,
        )

    frontier: List[Tuple[str, str, Optional[str]]] = list(recruited_map.values())
    per_round_counts: List[int] = [len(recruited_map)]
    saturated_kmers: Set[str] = set()
    stop_reason = "MAX_ROUNDS_REACHED"
    rounds_done = 0

    for _round_idx in range(1, max_rounds + 1):
        rounds_done = _round_idx
        frontier_seqs: List[str] = []
        bait_oriented: Set[str] = set()
        for _rid, r1, r2 in frontier:
            frontier_seqs.append(r1)
            for ck in _extract_terminal_canonical_kmers(r1, k_nt, host_mask):
                if ck not in saturated_kmers:
                    bait_oriented.add(ck)
                    bait_oriented.add(revcomp(ck))
            if r2:
                frontier_seqs.append(r2)
                for ck in _extract_terminal_canonical_kmers(r2, k_nt, host_mask):
                    if ck not in saturated_kmers:
                        bait_oriented.add(ck)
                        bait_oriented.add(revcomp(ck))

        if not bait_oriented:
            stop_reason = "GROWTH_PLATEAU_REACHED"
            break

        if _estimate_frontier_branching(frontier_seqs, k=min(k_nt, 17)) > max_branching_degree:
            stop_reason = "BRANCHING_CEILING_EXCEEDED"
            break

        # Stride-1 for small pools (<5k pairs), stride-4 for large metagenomes (guarantees >=24 bp overlap hit)
        scan_step = 4 if len(unrecruited) > 5000 else 1
        newly_added: List[Tuple[str, str, Optional[str]]] = []
        still_unrecruited: List[Tuple[str, str, Optional[str]]] = []
        kmer_hits: Dict[str, int] = {}
        ceiling_hit = False

        for pair in unrecruited:
            rid, r1, r2 = pair
            if ceiling_hit or not bait_oriented:
                still_unrecruited.append(pair)
                continue
            hit_k = _find_bait_hit_kmer(r1, bait_oriented, k_nt, scan_step)
            if hit_k is None and r2 is not None:
                hit_k = _find_bait_hit_kmer(r2, bait_oriented, k_nt, scan_step)
            if hit_k is None:
                still_unrecruited.append(pair)
                continue
            if _is_host_decoy_pair(r1, r2, host_mask, k_nt):
                filtered_decoys += 1
                continue
            recruited_map[rid] = pair
            newly_added.append(pair)
            ck_hit = canonical_kmer(hit_k)
            cnt = kmer_hits.get(ck_hit, 0) + 1
            kmer_hits[ck_hit] = cnt
            if cnt >= max_kmer_fanout:
                saturated_kmers.add(ck_hit)
                bait_oriented.discard(ck_hit)
                bait_oriented.discard(revcomp(ck_hit))
            if len(recruited_map) >= max_recruited_pairs:
                ceiling_hit = True

        unrecruited = still_unrecruited
        prev_count = per_round_counts[-1]
        per_round_counts.append(len(recruited_map))
        growth = len(newly_added) / float(max(1, prev_count))

        if ceiling_hit:
            stop_reason = "MAX_RECRUITED_CEILING"
            break
        if growth < min_growth_rate:
            stop_reason = "GROWTH_PLATEAU_REACHED"
            break
        frontier = newly_added

    ordered_pairs = [recruited_map[rid] for rid in sorted(recruited_map)]
    return RecruitmentResult(
        recruited_pairs=ordered_pairs,
        rounds_executed=rounds_done,
        stop_reason=stop_reason,
        per_round_counts=per_round_counts,
        filtered_host_decoys_count=filtered_decoys,
    )
