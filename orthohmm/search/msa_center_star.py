"""Built-in center-star MSA construction, replacing the MAFFT subprocess.

Algorithm: pick a center sequence (the median-length member of the
orthogroup), align every other member to it with banded Needleman-Wunsch
(C/OpenMP), then project all pairwise alignments onto the center's
coordinate system to produce a consistent multiple alignment.

This is a standard approach for closely related sequences (which is what
orthogroups are by definition) and avoids the MAFFT dependency entirely.

For highly divergent protein families (multi-domain, large indels),
progressive alignment with a guide tree is more accurate — but that's
rarely the case for orthogroups within a single clade.
"""

from __future__ import annotations

import ctypes
from pathlib import Path as _Path
from typing import List, Optional

import numpy as np

from .sequences import encode_sequence as _encode_sequence


_pa_lib = None
PROFILE_PROJECTION_POLICIES = ("legacy", "residue_preserving")
WEIGHTED_PROJECTION_MODES = ("henikoff", "henikoff_cluster")


def validate_profile_projection_policy(policy):
    if policy not in PROFILE_PROJECTION_POLICIES:
        raise ValueError("Unknown center-star projection policy")
    return policy


def validate_profile_projection_combination(policy, sequence_weighting="none", alignment_policy="off"):
    """Allow only the two preregistered weighting/repair combinations."""
    validate_profile_projection_policy(policy)
    if policy != "legacy" and (
        sequence_weighting not in ("none", *WEIGHTED_PROJECTION_MODES) or alignment_policy != "off"
    ):
        raise ValueError("Combined projection repair and weighting/alignment guards require a separate experiment")
    return policy


def _load_pair_align():
    """Lazy-load the C pair_align.so shared library."""
    global _pa_lib
    if _pa_lib is not None:
        return _pa_lib
    so_path = _Path(__file__).resolve().parent / "csrc" / "pair_align.so"
    try:
        lib = ctypes.cdll.LoadLibrary(str(so_path))
    except OSError as error:
        raise RuntimeError(
            "MSA-profile expansion requires the native pair_align.so kernel. "
            "Install a C compiler with OpenMP support and rebuild OrthoHMM "
            "from source on this machine. The Numba search fallback does not "
            "provide MSA-profile alignment."
        ) from error
    lib.batch_pair_align_c.restype = None
    lib.batch_pair_align_c.argtypes = [
        ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p,  # seqs_flat, offsets, lengths
        ctypes.c_void_p,                                     # sub_matrix
        ctypes.c_int32, ctypes.c_int32,                     # gap_open, gap_extend
        ctypes.c_void_p, ctypes.c_int32,                    # pairs, M
        ctypes.c_int32,                                      # band_width
        ctypes.c_void_p, ctypes.c_void_p,                   # out_a, out_b
        ctypes.c_void_p, ctypes.c_int32,                    # out_lens, max_align_len
        ctypes.c_void_p,                                     # out_scores
    ]
    lib.pair_align_set_num_threads.restype = None
    lib.pair_align_set_num_threads.argtypes = [ctypes.c_int32]
    _pa_lib = lib
    return _pa_lib


def center_star_msa(
    sequences: List[str],
    sub_matrix: np.ndarray,
    gap_open: int = -11,
    gap_extend: int = -1,
    band_width: int = 0,
    n_threads: int = 1,
    projection_policy: str = "legacy",
) -> Optional[List[str]]:
    """Build a center-star MSA from a list of protein strings.

    Returns aligned sequences (with '-' as gap) in the input order, or
    None if the alignment could not be built.

    The default legacy projection preserves historical behavior. The opt-in
    residue_preserving policy repairs insertion coordinates and separates
    unknown input residues from traceback gaps, then checks row integrity.

    Steps
    -----
    1. Pick center = the member with median length.
    2. Align every other member to center using banded NW.
    3. Scan all pairwise alignments: for each center position, find the
       max number of inserted residues across all members. Insert that
       many columns into the output MSA.
    4. Project each member onto the merged coordinate system.
    """
    validate_profile_projection_policy(projection_policy)
    preserve_residues = projection_policy == "residue_preserving"
    n = len(sequences)
    if n < 2:
        if preserve_residues:
            return [bytes(_aa_to_char(aa) for aa in _encode_sequence(s)).decode("ascii")
                    for s in sequences]
        return sequences

    # Encode everything to uint8
    encoded = [_encode_sequence(s) for s in sequences]
    if preserve_residues:
        # The kernel scores unknowns neutrally, but reserves 20 for traceback gaps.
        for sequence in encoded:
            sequence[sequence == 20] = 21
    lens = np.array([len(e) for e in encoded], dtype=np.int32)

    # Center = median length (argmedian)
    sorted_idx = np.argsort(lens)
    center_idx = int(sorted_idx[n // 2])

    # Build flat array for C
    offsets = np.zeros(n, dtype=np.int64)
    offsets[1:] = np.cumsum(lens.astype(np.int64))[:-1]
    flat = np.concatenate(encoded).astype(np.uint8)

    # Pairs: (other, center) for each other != center
    other_idx = [i for i in range(n) if i != center_idx]
    if not other_idx:
        return [sequences[center_idx]]
    pairs = np.array([(i, center_idx) for i in other_idx], dtype=np.int32)
    M = len(pairs)

    # Allocate output buffers. Worst case alignment length = la + lb.
    max_align_len = int(lens.max() * 2 + 4)

    out_a = np.zeros(M * max_align_len, dtype=np.uint8)
    out_b = np.zeros(M * max_align_len, dtype=np.uint8)
    out_lens = np.zeros(M, dtype=np.int32)
    out_scores = np.zeros(M, dtype=np.int32)

    lib = _load_pair_align()
    lib.pair_align_set_num_threads(n_threads)

    _sm = np.ascontiguousarray(sub_matrix, dtype=np.int8)
    _pr = np.ascontiguousarray(pairs.flatten(), dtype=np.int32)

    lib.batch_pair_align_c(
        flat.ctypes.data, offsets.ctypes.data, lens.ctypes.data,
        _sm.ctypes.data,
        int(gap_open), int(gap_extend),
        _pr.ctypes.data, M,
        int(band_width),
        out_a.ctypes.data, out_b.ctypes.data,
        out_lens.ctypes.data, int(max_align_len),
        out_scores.ctypes.data,
    )

    # Project: for each center position (0..L_center), determine how many
    # "inserted" (non-center) residues appear there across all pairs.
    L_center = int(lens[center_idx])

    # Distances between consecutive non-gap positions give the number of
    # insertions before each center residue, including the trailing sentinel.
    max_insert = np.zeros(L_center + 1, dtype=np.int32)
    for p, length in enumerate(out_lens):
        if length == 0:
            return None
        start = p * max_align_len
        matches = np.flatnonzero(out_b[start:start + length] != 20)
        runs = np.diff(matches, prepend=-1, append=length) - 1
        np.maximum(max_insert[:len(runs)], runs, out=max_insert[:len(runs)])

    msa_len = L_center + int(max_insert.sum())
    # Legacy offsets exclude the current insertion span, even when that
    # makes an insertion collide with a preceding residue.
    insert_start = np.arange(L_center + 1, dtype=np.int32)
    if preserve_residues:
        insert_start += np.cumsum(max_insert, dtype=np.int32)
    else:
        insert_start[1:] += np.cumsum(max_insert[:-1], dtype=np.int32)

    aligned = [None] * n
    center = np.full(msa_len, ord("-"), dtype=np.uint8)
    center[insert_start[:L_center]] = _AA_CHARS[encoded[center_idx]]
    aligned[center_idx] = center.tobytes().decode("ascii")

    for p, member in enumerate(other_idx):
        start = p * max_align_len
        span = slice(start, start + out_lens[p])
        residues = out_a[span]
        gaps = out_b[span] == 20
        positions = np.arange(len(residues), dtype=np.int32)
        center_pos = positions - np.cumsum(gaps, dtype=np.int32) + gaps
        slots = insert_start[center_pos]
        if gaps.any():
            previous = np.maximum.accumulate(np.where(gaps, -1, positions))
            insertion = positions[gaps] - previous[gaps] - 1
            slots[gaps] += insertion - max_insert[center_pos[gaps]]

        valid = residues < 20
        if preserve_residues:
            valid |= residues == 21
        valid &= (slots >= 0) & (slots < msa_len)
        # The legacy walk overwrites a slot with its last non-gap residue.
        # Explicitly select that position; repeated fancy indices are unordered.
        last = np.full(msa_len, -1, dtype=np.int32)
        np.maximum.at(last, slots[valid], positions[valid])
        filled = last >= 0
        row = np.full(msa_len, ord("-"), dtype=np.uint8)
        row[filled] = _AA_CHARS[residues[last[filled]]]
        aligned[member] = row.tobytes().decode("ascii")

    # Every position should be filled. Anything still None → fallback.
    for k in range(n):
        if aligned[k] is None:
            return None
        if preserve_residues:
            expected = bytes(_aa_to_char(aa) for aa in encoded[k]).decode("ascii")
            if aligned[k].replace("-", "") != expected:
                raise ValueError("Center-star projection changed source residues")

    return aligned


# ASCII codes for AA alphabet ACDEFGHIKLMNPQRSTVWY
_AA_CHARS = np.array(
    [ord(c) for c in "ACDEFGHIKLMNPQRSTVWY"] + [ord("X")] * 12,
    dtype=np.uint8,
)


def _aa_to_char(aa_idx: int) -> int:
    if 0 <= aa_idx < 32:
        return int(_AA_CHARS[aa_idx])
    return ord("X")
