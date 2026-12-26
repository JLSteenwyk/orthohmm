"""Multi-sequence profile HMM construction from MSAs.

Builds position-specific scoring profiles (PSSMs) from multiple
sequence alignments, for iterative profile-based search.

Pipeline:
  1. Align orthogroup members with the built-in center-star MSA
  2. Compute position frequency matrix with BLOSUM pseudocounts
  3. Convert to log-odds emission scores
  4. Use with existing batch_viterbi_c infrastructure
"""

from dataclasses import dataclass, field
from functools import lru_cache
from typing import List, Optional

import numpy as np

from .matrices import ALPHABET, ALPHABET_SIZE
from .sequences import encode_sequence
from .msa_center_star import center_star_msa
from .sequence_weights import (
    profile_sequence_weights, validate_profile_sequence_weighting,
)


@dataclass
class MSAProfile:
    """MSA-derived position-specific profile."""
    length: int                      # number of retained match columns
    match_emissions: np.ndarray      # (L, 20) int8 log-odds emission scores
    insert_emissions: np.ndarray     # (20,) int8, uniform -1
    transitions: np.ndarray          # (7,) int32, uniform across positions
    consensus: np.ndarray            # uint8 consensus sequence for prefilter use
    member_ids: List[str] = field(default_factory=list)  # source genes
    sequence_weighting: str = "none"
    member_species: Optional[list] = None
    effective_sequence_count: Optional[float] = None
    projection_policy: str = "legacy"


# Spawn unpickles this function by module name. Keep it with the builder so
# construction workers do not load the scoring engine or its JIT runtime.
_DECODE_TABLE = ALPHABET.encode("ascii").ljust(256, b"X")


def _decode_sequence(sequence: np.ndarray) -> str:
    if isinstance(sequence, np.ndarray) and sequence.dtype == np.uint8 and sequence.ndim == 1:
        return sequence.tobytes().translate(_DECODE_TABLE).decode("ascii")
    return "".join(
        ALPHABET[int(amino_acid)] if amino_acid < 20 else "X"
        for amino_acid in sequence
    )


def _build_profile_worker(task):
    cluster_id, member_ids, sequences, sub_matrix, background = task[:5]
    options = task[5] if len(task) == 6 else {}
    try:
        profile = build_msa_profile(
            [_decode_sequence(sequence) for sequence in sequences],
            member_ids,
            sub_matrix,
            background,
            **options,
        )
    except Exception as error:
        raise RuntimeError(
            f"Profile construction failed for cluster {cluster_id}: {error}"
        ) from error
    return cluster_id, profile


def _build_profile_batch(tasks):
    return [_build_profile_worker(task) for task in tasks]


def encode_alignment(aligned_seqs: List[str]) -> np.ndarray:
    """Encode aligned sequences as int8 array with 20=gap/unknown.

    Returns (n_seqs, alignment_length) int8.
    """
    if not aligned_seqs:
        return np.empty((0, 0), dtype=np.int8)

    L = len(aligned_seqs[0])
    n = len(aligned_seqs)
    enc = np.full((n, L), ALPHABET_SIZE, dtype=np.int8)  # 20 = gap/unknown

    for i, seq in enumerate(aligned_seqs):
        if len(seq) > L:
            raise IndexError("Alignment row exceeds first row length")
        enc[i, :len(seq)] = encode_sequence(seq)
    return enc


def _weighted_counts(bins, weights):
    """Sum each (column, residue) bin in original row order, as in weights[rows].sum()."""
    width = bins.shape[1]
    sizes = np.bincount(bins.ravel(), minlength=width * 21)
    first = np.cumsum(sizes) - sizes
    # A weighted bincount would accumulate sequentially rather than using
    # NumPy's pairwise reduction. Even tiny changes can break consensus ties.
    rows = np.argsort(bins, axis=None, kind="stable") // width
    counts = np.zeros(len(sizes), dtype=np.float64)
    for size in np.unique(sizes[sizes > 0]):
        selected = np.flatnonzero(sizes == size)
        positions = first[selected, None] + np.arange(size)
        counts[selected] = weights[rows[positions]].sum(axis=1)
    return counts.reshape(width, 21)[:, :20].copy()


def _score_columns(columns, sub_pseudo, bg_freqs, alpha, weights):
    """Score a block of retained columns in the scalar accumulation order."""
    if columns.dtype == np.int8 and columns.shape[0] <= 200:
        # One histogram per column, with a spare bin for gaps and unknowns.
        keys = np.where((columns >= 0) & (columns < 20), columns, 20)
        bins = keys + 21 * np.arange(columns.shape[1], dtype=np.intp)
        if weights is None:
            hist = np.bincount(bins.ravel(order="K"), minlength=21*columns.shape[1])
            counts = hist.reshape(-1, 21)[:, :20].astype(np.float64)
        else:
            counts = _weighted_counts(bins, weights)
    else:
        counts = np.empty((columns.shape[1], 20), dtype=np.float64)
        for a in range(20):
            counts[:, a] = (columns == a).sum(axis=0)
    totals = counts.sum(axis=1, keepdims=True)
    empty = totals[:, 0] == 0
    totals[empty] = 1
    empirical = counts / totals

    # A matrix product can reorder the additions and change consensus ties.
    pseudo = np.zeros_like(counts)
    for a in range(20):
        pseudo += empirical[:, a:a+1] * sub_pseudo[a]
    pseudo[pseudo.sum(axis=1) == 0] = bg_freqs
    probs = (totals * empirical + alpha * pseudo) / (totals + alpha)
    np.divide(probs, probs.sum(axis=1, keepdims=True), out=probs, where=~empty[:, None])
    probs[empty] = bg_freqs

    positive = probs > 0
    odds = np.ones_like(probs)
    np.divide(probs, bg_freqs, out=odds, where=positive)
    scores = 2.0 * np.log2(odds)
    scores[~positive] = -10
    return np.clip(np.rint(scores), -128, 127).astype(np.int8), np.argmax(probs, axis=1)


def _substitution_prior(sub_matrix, bg_freqs):
    # Keep scalar powers and row normalization: vectorized powers can
    # perturb floating-point ties in the consensus.
    prior = np.empty((20, 20), dtype=np.float64)
    for a in range(20):
        for b in range(20):
            prior[a, b] = (2.0 ** (sub_matrix[a, b] / 2.0)) * bg_freqs[b]
        total = prior[a].sum()
        if total > 0:
            prior[a] /= total
    return prior


@lru_cache(maxsize=8)
def _cached_prior(matrix_bytes, background_bytes):
    matrix = np.frombuffer(matrix_bytes, dtype=np.int8).reshape(20, 20)
    background = np.frombuffer(background_bytes, dtype=np.float64)
    prior = _substitution_prior(matrix, background)
    prior.flags.writeable = False
    return prior


def compute_pssm(
    encoded_msa: np.ndarray,
    sub_matrix: np.ndarray,
    bg_freqs: np.ndarray,
    pseudocount_weight: float = 5.0,
    gap_fraction_threshold: float = 0.5,
    sequence_weights: Optional[np.ndarray] = None,
) -> tuple:
    """Compute position-specific scoring matrix from encoded MSA.

    Parameters
    ----------
    encoded_msa : (n_seqs, L) int8, values 0-19 for amino acids, 20 for gap/unknown
    sub_matrix : (20, 20) int8 substitution matrix (for pseudocounts)
    bg_freqs : (20,) float64 background frequencies
    pseudocount_weight : BLOSUM pseudocount weight
    gap_fraction_threshold : retain only columns with gap/unknown fraction
        strictly below this value (equal fractions are dropped)
    sequence_weights : optional nonnegative row counts, summing to effective N;
        these alter emissions only, not the historical match-column mask

    Returns
    -------
    pssm : (L_match, 20) int8 log-odds scores
    match_mask : (L,) bool, True for match columns (retained in PSSM)
    consensus : (L_match,) uint8 consensus sequence
    """
    n, L = encoded_msa.shape
    if sequence_weights is not None:
        sequence_weights = np.asarray(sequence_weights, dtype=np.float64)
        if (sequence_weights.shape != (n,)
                or not np.isfinite(sequence_weights).all()
                or np.any(sequence_weights < 0)
                or not np.isfinite(sequence_weights.sum())
                or (n and sequence_weights.sum() <= 0)):
            raise ValueError("Sequence weights must be finite nonnegative row counts with positive total")
    if n == 0:
        return (np.empty((0, 20), dtype=np.int8),
                np.zeros(L, dtype=bool), np.empty(0, dtype=np.uint8))

    # Compute gap fraction per column
    gap_counts = (encoded_msa == 20).sum(axis=0)
    gap_frac = gap_counts / n
    match_mask = gap_frac < gap_fraction_threshold

    L_match = int(match_mask.sum())
    if L_match == 0:
        return (np.empty((0, 20), dtype=np.int8),
                match_mask,
                np.empty(0, dtype=np.uint8))

    pssm = np.zeros((L_match, 20), dtype=np.int8)
    consensus = np.zeros(L_match, dtype=np.uint8)

    # Spawned workers receive new arrays for each family. Cache by value,
    # not identity, so changes to either input invalidate the prior.
    if (type(sub_matrix) is np.ndarray and sub_matrix.dtype == np.int8
            and sub_matrix.shape == (20, 20) and type(bg_freqs) is np.ndarray
            and bg_freqs.dtype == np.float64 and bg_freqs.shape == (20,)):
        sub_pseudo = _cached_prior(sub_matrix.tobytes(), bg_freqs.tobytes())
    else:
        sub_pseudo = _substitution_prior(sub_matrix, bg_freqs)

    if ((sequence_weights is None or (encoded_msa.dtype == np.int8 and n <= 200))
            and pseudocount_weight >= 0
            and np.all(np.asarray(bg_freqs) > 0) and np.isfinite(sub_pseudo).all()):
        indices = np.flatnonzero(match_mask)
        # Bound the temporary frequency and probability tables on long MSAs.
        for start in range(0, L_match, 1024):
            block = slice(start, start + 1024)
            pssm[block], consensus[block] = _score_columns(
                encoded_msa[:, indices[block]], sub_pseudo, bg_freqs, pseudocount_weight, sequence_weights
            )
        return pssm, match_mask, consensus

    match_idx = 0
    for col in range(L):
        if not match_mask[col]:
            continue

        # Position frequency: count of each AA at this column
        pfm = np.zeros(20, dtype=np.float64)
        for a in range(20):
            rows = encoded_msa[:, col] == a
            pfm[a] = (rows.sum() if sequence_weights is None
                      else sequence_weights[rows].sum())

        n_aa = pfm.sum()  # non-gap count
        if n_aa == 0:
            # All gaps — use background
            probs = bg_freqs.copy()
        else:
            # Empirical probability
            emp_prob = pfm / n_aa

            # Pseudocount: mix observed with substitution-matrix-derived distribution
            pseudo_prob = np.zeros(20, dtype=np.float64)
            for a in range(20):
                if pfm[a] > 0:
                    weight = pfm[a] / n_aa
                    pseudo_prob += weight * sub_pseudo[a]
            if pseudo_prob.sum() == 0:
                pseudo_prob = bg_freqs.copy()

            # Combine non-gap counts with pseudocount weight alpha.
            # p(b) = (n*emp_prob(b) + alpha*pseudo_prob(b)) / (n + alpha)
            alpha = pseudocount_weight
            probs = (n_aa * emp_prob + alpha * pseudo_prob) / (n_aa + alpha)
            probs = probs / probs.sum()  # normalize

        # Log-odds vs background
        for b in range(20):
            if probs[b] > 0 and bg_freqs[b] > 0:
                score = 2.0 * np.log2(probs[b] / bg_freqs[b])
                pssm[match_idx, b] = np.clip(round(score), -128, 127)
            else:
                pssm[match_idx, b] = -10

        # Consensus = maximum pseudocount-adjusted probability, not raw count.
        consensus[match_idx] = int(np.argmax(probs))
        match_idx += 1

    return pssm, match_mask, consensus


def build_msa_profile(
    sequences: List[str],
    ids: List[str],
    sub_matrix: np.ndarray,
    bg_freqs: np.ndarray,
    gap_open: int = -12,
    gap_extend: int = -3,
    align_threads: int = 1,
    sequence_weighting: str = "none",
    species=None,
    projection_policy: str = "legacy",
) -> Optional[MSAProfile]:
    """Build a multi-sequence profile from a list of sequences.

    Uses the built-in center-star MSA (banded Needleman-Wunsch + projection)
    — no external aligner dependency.

    Returns None if profile can't be built (too few sequences, etc.).
    """
    validate_profile_sequence_weighting(sequence_weighting)
    from .msa_center_star import validate_profile_projection_policy
    validate_profile_projection_policy(projection_policy)
    if len(ids) != len(sequences):
        raise ValueError("Profile sequences and member IDs must align")
    if sequence_weighting == "species_henikoff_cluster" and (
        species is None or len(species) != len(sequences)
    ):
        raise ValueError("Species weighting requires one valid species label per row")
    if len(sequences) < 2:
        return None

    aligned = center_star_msa(sequences, sub_matrix,
                              gap_open=gap_open, gap_extend=gap_extend,
                              n_threads=align_threads,
                              **({"projection_policy": projection_policy}
                                 if projection_policy != "legacy" else {}))
    if aligned is None:
        return None

    # Encode
    enc = encode_alignment(aligned)
    if enc.size == 0:
        return None

    # Compute PSSM
    weights = None
    if sequence_weighting != "none":
        weights = profile_sequence_weights(enc, sequence_weighting, species)
        if weights.sum() <= 0:
            return None
    pssm, match_mask, consensus = compute_pssm(
        enc, sub_matrix, bg_freqs,
        **({"sequence_weights": weights} if weights is not None else {}),
    )
    if pssm.shape[0] == 0:
        return None

    # Standard HMM parameters
    insert_emissions = np.full(ALPHABET_SIZE, -1, dtype=np.int8)
    gap_close = max(gap_extend + 1, -1)
    transitions = np.array([
        0, gap_open, gap_open, gap_close, gap_extend, gap_close, gap_extend
    ], dtype=np.int32)

    return MSAProfile(
        length=pssm.shape[0],
        match_emissions=pssm,
        insert_emissions=insert_emissions,
        transitions=transitions,
        consensus=consensus,
        member_ids=list(ids),
        sequence_weighting=sequence_weighting,
        member_species=list(species) if species is not None else None,
        effective_sequence_count=float(weights.sum()) if weights is not None else float(len(sequences)),
        projection_policy=projection_policy,
    )
