"""A bounded, positional second look at missing taxa, using the existing HMM scorer."""
from numbers import Integral

import numpy as np
from numba import njit

from . import engine, prefilter
from .sequences import SpeciesSequences

_MAX_POSTINGS = 64


@njit(cache=True, nogil=True)
def _coherent_targets(flat, starts, lengths, target_lengths, offsets, entries, cap):
    """Portable equivalent of coherent_targets_c. Skip low-information words."""
    nt = len(target_lengths)
    scratch = np.zeros((nt, 4), np.int32)
    seen = np.empty(nt, np.int32)
    result = np.full(len(starts), -1, np.int32)
    for i in range(len(starts)):
        used = code = span = 0
        for j in range(lengths[i]):
            aa = flat[starts[i] + j]
            if aa >= 20:
                span = code = 0
                continue
            code = (code % 160000) * 20 + int(aa)
            span += 1
            if span < 5:
                continue
            begin, end = offsets[code], offsets[code + 1]
            if end - begin > cap:
                continue
            for k in range(begin, end):
                t = entries[k] >> 32
                pos = entries[k] & 0xffffffff
                row = scratch[t]
                if row[0] == j:
                    continue
                if row[3] == 0:
                    seen[used] = t
                    used += 1
                elif pos > row[1] and abs((j - row[0]) - (pos - row[1])) <= 8:
                    row[2] += 1
                row[0] = j
                row[1] = pos
                row[3] += 1
        best = 0.
        for k in range(used):
            t = seen[k]
            row = scratch[t]
            if row[2]:
                support = 4. * row[2] + row[3]
                value = support * support / (target_lengths[t] + 40.)
                if value > best or (value == best and t < result[i]):
                    result[i] = t
                    best = value
            row[:] = 0
    return result


def _check_layout(batch):
    n = batch.num_sequences
    if n > np.iinfo(np.int32).max:
        raise ValueError("Too many sequences for local index")
    for a, dtype in ((batch.flat_sequences, np.uint8), (batch.offsets, np.int64),
                     (batch.lengths, np.int32)):
        if a.dtype != dtype or a.ndim != 1 or not a.flags.c_contiguous or not a.flags.aligned:
            raise ValueError("Invalid packed sequence layout")
    if (len(batch.lengths) != n or len(batch.offsets) != n or
            np.any(batch.offsets < 0) or np.any(batch.lengths < 0) or
            np.any(batch.offsets > len(batch.flat_sequences) - batch.lengths.astype(np.int64))):
        raise ValueError("Invalid sequence offsets or lengths")


def coherent_targets(query, target, n_threads):
    """Select at most one target per query using ordered, full-alphabet 5-mers."""
    if (not isinstance(n_threads, Integral) or isinstance(n_threads, (bool, np.bool_))
            or not 1 <= n_threads <= np.iinfo(np.int32).max):
        raise ValueError("Invalid secondary search thread count")
    _check_layout(query)
    _check_layout(target)
    nq, nt = query.num_sequences, target.num_sequences
    if not nq or not nt or query.lengths.max() < 6 or target.lengths.max() < 6:
        return np.full(nq, -1, np.int32)
    offsets, entries, _ = prefilter.build_kmer_index(
        target.flat_sequences, target.offsets, target.lengths, k=5, alpha_size=20,
    )
    args = (query.flat_sequences, query.offsets, query.lengths, target.lengths,
            offsets, entries)
    lib, available = prefilter._load_c_prefilter()
    if not available or not hasattr(lib, "coherent_targets_c"):
        return _coherent_targets(*args, _MAX_POSTINGS)
    out = np.empty(nq, np.int32)
    pointers = [a.ctypes.data for a in args]
    status = lib.coherent_targets_c(
        nq, *pointers[:3], nt, *pointers[3:], _MAX_POSTINGS, int(min(n_threads, nq)),
        out.ctypes.data,
    )
    if status:
        raise MemoryError("Cannot allocate secondary search workspace")
    return out


@njit(cache=True, nogil=True)
def _gather(flat, offsets, lengths):
    result = np.empty(lengths.sum(), np.uint8)
    pos = 0
    for i in range(len(offsets)):
        start, n = offsets[i], lengths[i]
        result[pos:pos+n] = flat[start:start+n]
        pos += n
    return result


def search_missing(query, target, matrix_name, n_threads):
    """Score proposals, retaining local query IDs and the full target search space."""
    chosen = coherent_targets(query, target, n_threads)
    active = np.flatnonzero(chosen >= 0).astype(np.int32)
    lengths = query.lengths[active]
    packed = SpeciesSequences(
        query.species_file, range(len(active)),
        _gather(query.flat_sequences, query.offsets[active], lengths),
        np.cumsum(lengths, dtype=np.int64) - lengths, lengths,
    )
    result = engine._score_candidates(
        packed, target, chosen[active], np.arange(len(active) + 1, dtype=np.int64),
        engine.get_matrix(matrix_name), engine.get_background_freqs(matrix_name),
        *engine.get_ka_params(matrix_name), 64, n_threads, use_gpu=False,
    )
    result.query_indices = active[result.query_indices]
    return result
