"""6-Frame Translated Catalytic Seed Baiting (`viro_drift.translation_bait`)."""

from __future__ import annotations

import math
import pathlib
import shutil
import subprocess
from typing import Dict, Iterable, List, Optional, Set, Tuple

from viro_drift.host_partition import revcomp

# Standard NCBI Genetic Code (Table 1) for fast pure-Python 6-frame translation
_CODON_TABLE: Dict[str, str] = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

_BASE_IDX = {"A": 0, "C": 1, "G": 2, "T": 3}

# 11-Class Chemical Equivalence Reduced Amino Acid Alphabet (`P0-VD-2`)
_AA_REDUCED_GROUPS = {
    "I": "L", "L": "L", "M": "L", "V": "L",
    "F": "F", "Y": "F", "W": "F",
    "K": "K", "R": "K",
    "D": "D", "E": "D",
    "S": "S", "T": "S",
    "N": "N", "Q": "N",
    "A": "A",
    "C": "C",
    "G": "G",
    "H": "H",
    "P": "P",
}

_REDUCE_TRANS = str.maketrans(
    "ARNDCQEGHILKMFPSTWYVBZX*",
    "AKNDCDNGHLLKLFFSSLFXXXX*",
)

# Standard NCBI BLOSUM62 substitution matrix (20 standard amino acids) for local homology gating
_BLOSUM62_ORDER = "ARNDCQEGHILKMFPSTWYV"
_BLOSUM62_ROWS = (
    ( 4,-1,-2,-2, 0,-1,-1, 0,-2,-1,-1,-1,-1,-2,-1, 1, 0,-3,-2, 0),
    (-1, 5, 0,-2,-3, 1, 0,-2, 0,-3,-2, 2,-1,-3,-2,-1,-1,-3,-2,-3),
    (-2, 0, 6, 1,-3, 0, 0, 0, 1,-3,-3, 0,-2,-3,-2, 1, 0,-4,-2,-3),
    (-2,-2, 1, 6,-3, 0, 2,-1,-1,-3,-4,-1,-3,-3,-1, 0,-1,-4,-3,-3),
    ( 0,-3,-3,-3, 9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1),
    (-1, 1, 0, 0,-3, 5, 2,-2, 0,-3,-2, 1, 0,-3,-1, 0,-1,-2,-1,-2),
    (-1, 0, 0, 2,-4, 2, 5,-2, 0,-3,-3, 1,-2,-3,-1, 0,-1,-3,-2,-2),
    ( 0,-2, 0,-1,-3,-2,-2, 6,-2,-4,-4,-2,-3,-3,-2, 0,-2,-2,-3,-3),
    (-2, 0, 1,-1,-3, 0, 0,-2, 8,-3,-3,-1,-2,-1,-2,-1,-2,-2, 2,-3),
    (-1,-3,-3,-3,-1,-3,-3,-4,-3, 4, 2,-3, 1, 0,-3,-2,-1,-3,-1, 3),
    (-1,-2,-3,-4,-1,-2,-3,-4,-3, 2, 4,-2, 2, 0,-3,-2,-1,-2,-1, 1),
    (-1, 2, 0,-1,-3, 1, 1,-2,-1,-3,-2, 5,-1,-3,-1, 0,-1,-3,-2,-2),
    (-1,-1,-2,-3,-1, 0,-2,-3,-2, 1, 2,-1, 5, 0,-2,-1,-1,-1,-1, 1),
    (-2,-3,-3,-3,-2,-3,-3,-3,-1, 0, 0,-3, 0, 6,-4,-2,-2, 1, 3,-1),
    (-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4, 7,-1,-1,-4,-3,-2),
    ( 1,-1, 1, 0,-1, 0, 0, 0,-1,-2,-2, 0,-1,-2,-1, 4, 1,-3,-2,-2),
    ( 0,-1, 0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1, 1, 5,-2,-2, 0),
    (-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1, 1,-4,-3,-2,11, 2,-3),
    (-2,-2,-2,-3,-2,-1,-2,-3, 2,-1,-1,-2,-1, 3,-3,-2,-2, 2, 7,-1),
    ( 0,-3,-3,-3,-1,-2,-2,-3,-3, 3, 1,-2, 1,-1,-2,-2, 0,-3,-1, 4),
)
_BLOSUM62: Dict[str, Dict[str, int]] = {
    a: {b: _BLOSUM62_ROWS[i][j] for j, b in enumerate(_BLOSUM62_ORDER)}
    for i, a in enumerate(_BLOSUM62_ORDER)
}


def shannon_entropy_nt(window: str) -> float:
    """Compute nucleotide Shannon entropy in bits over {A, C, G, T}."""
    u = window.upper()
    c_a = u.count("A")
    c_c = u.count("C")
    c_g = u.count("G")
    c_t = u.count("T")
    total = c_a + c_c + c_g + c_t
    if total == 0:
        return 0.0
    inv = 1.0 / float(total)
    ent = 0.0
    for c in (c_a, c_c, c_g, c_t):
        if c > 0:
            p = c * inv
            ent -= p * math.log2(p)
    return ent


def mask_low_complexity_nt(seq: str, window_size: int = 24, min_entropy_bits: float = 1.20) -> str:
    """Mask low-complexity sliding windows (H < 1.20 bits) to 'N' in O(n) time (`P0-VD-1`)."""
    s = seq.upper()
    n = len(s)
    if n == 0:
        return ""
    if n < window_size:
        return "N" * n if shannon_entropy_nt(s) < min_entropy_bits else s

    counts = [0, 0, 0, 0]
    total = 0
    for ch in s[:window_size]:
        idx = _BASE_IDX.get(ch)
        if idx is not None:
            counts[idx] += 1
            total += 1

    # Precompute c * log2(c) for 0..window_size so H = log2(total) - sum(c*log2(c))/total
    clog2 = [0.0] + [c * math.log2(c) for c in range(1, window_size + 1)]
    log2_t = [0.0] + [math.log2(t) for t in range(1, window_size + 1)]

    low_starts: List[int] = []
    for i in range(0, n - window_size + 1):
        if total == 0:
            ent = 0.0
        else:
            ent = log2_t[total] - (
                clog2[counts[0]] + clog2[counts[1]] + clog2[counts[2]] + clog2[counts[3]]
            ) / float(total)
        if ent < min_entropy_bits:
            low_starts.append(i)
        if i + window_size < n:
            out_idx = _BASE_IDX.get(s[i])
            if out_idx is not None:
                counts[out_idx] -= 1
                total -= 1
            in_idx = _BASE_IDX.get(s[i + window_size])
            if in_idx is not None:
                counts[in_idx] += 1
                total += 1

    if not low_starts:
        return s

    chars = list(s)
    last_end = -1
    for st in low_starts:
        fill_from = st if st > last_end else last_end
        fill_to = st + window_size
        for j in range(fill_from, fill_to):
            chars[j] = "N"
        last_end = fill_to
    return "".join(chars)


def _translate_frame_fast(seq: str) -> str:
    codons = _CODON_TABLE
    n = len(seq) - (len(seq) % 3)
    return "".join(codons.get(seq[i : i + 3], "X") for i in range(0, n, 3))


def translate_6frames(seq: str) -> List[Tuple[str, str]]:
    """Translate nucleotide sequence across all 6 reading frames (+0,+1,+2,-0,-1,-2)."""
    s = seq.upper().replace("U", "T")
    rc = revcomp(s)
    frames: List[Tuple[str, str]] = []
    for strand_label, template in (("+", s), ("-", rc)):
        for offset in (0, 1, 2):
            sub = template[offset:]
            trim_len = (len(sub) // 3) * 3
            if trim_len < 15:
                frames.append((f"{strand_label}{offset}", ""))
                continue
            frames.append((f"{strand_label}{offset}", _translate_frame_fast(sub[:trim_len])))
    return frames


def _reduce_peptide(peptide: str) -> str:
    return peptide.upper().translate(_REDUCE_TRANS)


class ReducedAlphabetSeedIndex:
    """Collinear reduced-alphabet and exact-peptide viral seed index with BLOSUM62 homology gating (`P0-VD-1`, `P0-VD-2`)."""

    def __init__(
        self,
        seeds: Dict[str, str],
        k_reduced: int = 5,
        k_exact: int = 7,
        min_blosum62_score: int = 42,
        min_exact_aa: int = 7,
    ) -> None:
        self.k_reduced = k_reduced
        self.k_exact = k_exact
        self.min_blosum62_score = min_blosum62_score
        self.min_exact_aa = min_exact_aa
        # reduced_kmer -> list of (seed_id, pos)
        self.reduced_map: Dict[str, List[Tuple[str, int]]] = {}
        # exact_kmer -> list of (seed_id, pos)
        self.exact_map: Dict[str, List[Tuple[str, int]]] = {}
        self.seed_exact: Dict[str, str] = {}
        self.seed_reduced: Dict[str, str] = {}

        for seed_id, aa_seq in seeds.items():
            clean_aa = aa_seq.upper().strip()
            self.seed_exact[seed_id] = clean_aa
            self.seed_reduced[seed_id] = _reduce_peptide(clean_aa)
            for seg_seq, seg_offset in self._valid_segments(clean_aa):
                for i in range(0, len(seg_seq) - k_exact + 1):
                    ek = seg_seq[i : i + k_exact]
                    if len(set(ek)) >= 3:
                        self.exact_map.setdefault(ek, []).append((seed_id, seg_offset + i))
                red_seg = _reduce_peptide(seg_seq)
                for i in range(0, len(red_seg) - k_reduced + 1):
                    rk = red_seg[i : i + k_reduced]
                    if "X" not in rk and len(set(rk)) >= 3:
                        self.reduced_map.setdefault(rk, []).append((seed_id, seg_offset + i))

    @staticmethod
    def _valid_segments(aa_seq: str) -> List[Tuple[str, int]]:
        """Split translated polypeptide on '*' and 'X' so masked/stop residues never match (`P0-VD-1`)."""
        segments: List[Tuple[str, int]] = []
        start = 0
        n = len(aa_seq)
        i = 0
        while i < n:
            if aa_seq[i] in ("*", "X"):
                if i > start:
                    segments.append((aa_seq[start:i], start))
                start = i + 1
            i += 1
        if n > start:
            segments.append((aa_seq[start:n], start))
        return segments

    def _verify_blosum62_diagonal(
        self,
        seg_seq: str,
        q_local: int,
        seed_id: str,
        p_pos: int,
    ) -> bool:
        """Score ungapped local alignment along diagonal (p_pos - q_local) using BLOSUM62 (Kadane max-subarray)."""
        s_aa = self.seed_exact[seed_id]
        q0 = max(0, q_local - p_pos)
        p0 = p_pos - (q_local - q0)
        ln = min(len(seg_seq) - q0, len(s_aa) - p0)
        if ln < self.min_exact_aa:
            return False

        b62 = _BLOSUM62
        min_sc = self.min_blosum62_score
        min_ex = self.min_exact_aa
        cur_sc = 0
        cur_ex = 0
        for k in range(ln):
            qa = seg_seq[q0 + k]
            pa = s_aa[p0 + k]
            row = b62.get(qa)
            sc = row.get(pa, -4) if row is not None else -4
            nxt = cur_sc + sc
            if nxt > 0:
                cur_sc = nxt
                if qa == pa:
                    cur_ex += 1
                if cur_sc >= min_sc and cur_ex >= min_ex:
                    return True
            else:
                cur_sc = 0
                cur_ex = 0
        return False

    def match_read(self, nt_seq: str) -> Optional[Tuple[str, str]]:
        """Return (matched_seed_id, frame_label) if read matches any seed with BLOSUM62-verified collinear homology."""
        masked = mask_low_complexity_nt(nt_seq)
        if masked.count("N") == len(masked):
            return None

        kr = self.k_reduced
        ke = self.k_exact
        exact_map = self.exact_map
        reduced_map = self.reduced_map

        for frame_label, aa_full in translate_6frames(masked):
            if not aa_full:
                continue
            for seg_seq, seg_offset in self._valid_segments(aa_full):
                seg_len = len(seg_seq)
                if seg_len < kr:
                    continue
                tested_diags: Set[Tuple[str, int]] = set()

                # 1. Exact contiguous peptide match (>= 7 aa) + BLOSUM62 diagonal confirmation
                if seg_len >= ke:
                    for i in range(0, seg_len - ke + 1):
                        hits = exact_map.get(seg_seq[i : i + ke])
                        if hits:
                            for seed_id, p_pos in hits:
                                dkey = (seed_id, p_pos - i)
                                if dkey in tested_diags:
                                    continue
                                tested_diags.add(dkey)
                                if self._verify_blosum62_diagonal(seg_seq, i, seed_id, p_pos):
                                    return seed_id, frame_label

                # 2. Collinear reduced-alphabet double 5-mer match + BLOSUM62 diagonal confirmation (`P0-VD-2`)
                red_seg = _reduce_peptide(seg_seq)
                hits_by_seed: Dict[str, List[Tuple[int, int]]] = {}
                for i in range(0, seg_len - kr + 1):
                    r_hits = reduced_map.get(red_seg[i : i + kr])
                    if not r_hits:
                        continue
                    q_pos = seg_offset + i
                    for seed_id, p_pos in r_hits:
                        prev_list = hits_by_seed.setdefault(seed_id, [])
                        for q1, p1 in prev_list:
                            dq = q_pos - q1
                            dp = p_pos - p1
                            if kr <= dq <= 30 and abs(dq - dp) <= 2:
                                dkey = (seed_id, p_pos - i)
                                if dkey not in tested_diags:
                                    tested_diags.add(dkey)
                                    if self._verify_blosum62_diagonal(seg_seq, i, seed_id, p_pos):
                                        return seed_id, frame_label
                                dkey1 = (seed_id, p1 - (q1 - seg_offset))
                                if dkey1 not in tested_diags:
                                    tested_diags.add(dkey1)
                                    if self._verify_blosum62_diagonal(seg_seq, q1 - seg_offset, seed_id, p1):
                                        return seed_id, frame_label
                        prev_list.append((q_pos, p_pos))
        return None


def check_external_bait_tool(mode: str) -> str:
    """Verify external binary availability when diamond/hmmer mode is explicitly requested."""
    bin_name = "diamond" if mode == "diamond" else "hmmsearch"
    exe = shutil.which(bin_name)
    if exe is None:
        raise FileNotFoundError(
            f"Requested external mode '{mode}' requires '{bin_name}' in PATH."
        )
    return exe


def bait_reads_with_seeds(
    candidate_pairs: Iterable[Tuple[str, str, Optional[str]]],
    seeds: Dict[str, str],
    mode: str = "kmer_seed",
    seeds_path: Optional[pathlib.Path] = None,
    work_dir: Optional[pathlib.Path] = None,
) -> Tuple[Set[str], Dict[str, str]]:
    """Bait divergent viral candidate reads in 6-frame protein space.

    Returns (recruited_read_ids, seed_hit_map).
    """
    pairs_list = list(candidate_pairs)
    if mode in ("diamond", "hmmer"):
        exe = check_external_bait_tool(mode)
        if work_dir is not None and seeds_path is not None and mode == "diamond" and pairs_list:
            db_prefix = work_dir / "seed_db"
            query_fa = work_dir / "candidates_query.fasta"
            out_tsv = work_dir / "diamond_hits.tsv"
            with query_fa.open("w", encoding="utf-8") as qf:
                for rid, r1, r2 in pairs_list:
                    qf.write(f">{rid}/1\n{r1}\n")
                    if r2:
                        qf.write(f">{rid}/2\n{r2}\n")
            subprocess.run([exe, "makedb", "--in", str(seeds_path), "-d", str(db_prefix), "--quiet"], check=True)
            subprocess.run(
                [
                    exe, "blastx", "-d", str(db_prefix), "-q", str(query_fa),
                    "-o", str(out_tsv), "--ultra-sensitive", "-e", "1e-4",
                    "--outfmt", "6", "qseqid", "sseqid", "evalue", "--quiet",
                ],
                check=True,
            )
            recruited: Set[str] = set()
            hit_map: Dict[str, str] = {}
            if out_tsv.exists():
                for line in out_tsv.read_text(encoding="utf-8").splitlines():
                    parts = line.split("\t")
                    if len(parts) >= 2:
                        base_id = parts[0].rsplit("/", 1)[0]
                        recruited.add(base_id)
                        hit_map[base_id] = parts[1]
            return recruited, hit_map

    index = ReducedAlphabetSeedIndex(seeds)
    recruited_ids: Set[str] = set()
    seed_hits: Dict[str, str] = {}
    for rid, r1, r2 in pairs_list:
        m1 = index.match_read(r1)
        if m1 is not None:
            recruited_ids.add(rid)
            seed_hits[rid] = m1[0]
            continue
        if r2 is not None:
            m2 = index.match_read(r2)
            if m2 is not None:
                recruited_ids.add(rid)
                seed_hits[rid] = m2[0]
    return recruited_ids, seed_hits
