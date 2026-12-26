"""A bounded, positional second look at missing taxa, using the existing HMM scorer."""
from numbers import Integral

import numpy as np
from numba import njit

from . import engine, prefilter
from .sequences import SpeciesSequences


@njit(cache=True, nogil=True)
def _coherent_targets(flat, starts, lengths, target_lengths, offsets, entries, cap, reduced):
    """Portable equivalent of coherent_targets_c. Skip low-information words."""
    nt = len(target_lengths)
    alphabet, word_length = (9, 6) if reduced else (20, 5)
    scratch = np.zeros((nt, 4), np.int32)
    seen = np.empty(nt, np.int32)
    result = np.full(len(starts), -1, np.int32)
    for i in range(len(starts)):
        used = code = span = 0
        for j in range(lengths[i]):
            aa = flat[starts[i] + j]
            if aa >= alphabet:
                span = code = 0
                continue
            code = (code % 59049) * 9 + int(aa) if reduced else (code % 160000) * 20 + int(aa)
            span += 1
            if span < word_length:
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


@njit(cache=True)
def _limited_index(flat, offsets, lengths):
    """Order by gene then position, omitting overrepresented words entirely."""
    counts = np.zeros(9**6, np.uint8)
    for i in range(len(lengths)):
        code = span = 0
        for j in range(lengths[i]):
            aa = flat[offsets[i] + j]
            if aa > 8:
                code = span = 0
                continue
            code = (code % (9**5)) * 9 + int(aa)
            span += 1
            if span >= 6 and counts[code] <= 32:
                counts[code] += 1
    starts = np.zeros(len(counts) + 1, np.int64)
    for k in range(len(counts)):
        starts[k + 1] = starts[k] + (counts[k] if counts[k] <= 32 else 0)
    records = np.empty(starts[-1], np.int64)
    cursor = starts[:-1].copy()
    for i in range(len(lengths)):
        code = span = 0
        for j in range(lengths[i]):
            aa = flat[offsets[i] + j]
            if aa > 8:
                code = span = 0
                continue
            code = (code % (9**5)) * 9 + int(aa)
            span += 1
            if span >= 6 and counts[code] <= 32:
                records[cursor[code]] = (i << 32) | (j - 5)
                cursor[code] += 1
    return starts, records


def coherent_targets(query, target, n_threads, *, reduced_codes=None):
    """Nominate one target using full 5-mers or pre-encoded nine-class 6-mers."""
    if (not isinstance(n_threads, Integral) or isinstance(n_threads, (bool, np.bool_))
            or not 1 <= n_threads <= np.iinfo(np.int32).max):
        raise ValueError("Invalid secondary search thread count")
    _check_layout(query)
    _check_layout(target)
    reduced = reduced_codes is not None
    if reduced and (reduced_codes.dtype != np.uint8 or
                    reduced_codes.shape != query.flat_sequences.shape or
                    not reduced_codes.flags.c_contiguous):
        raise ValueError("Invalid reduced sequence layout")
    k, cap = (6, 32) if reduced else (5, 64)
    nq, nt = query.num_sequences, target.num_sequences
    if not nq or not nt or query.lengths.max() <= k or target.lengths.max() <= k:
        return np.full(nq, -1, np.int32)
    if reduced:
        target_flat = prefilter._remap_flat(
            target.flat_sequences, prefilter.REDUCED_ALPHA, len(target.flat_sequences)
        )
        starts, records = _limited_index(target_flat, target.offsets, target.lengths)
    else:
        index = prefilter.prepare_kmer_index(target, k=k, use_reduced_alphabet=False)
        starts, records = index.kmer_offsets, index.kmer_entries
    flat = reduced_codes if reduced else query.flat_sequences
    args = (flat, query.offsets, query.lengths, target.lengths, starts, records)
    lib, available = prefilter._load_c_prefilter()
    symbol = "coherent_reduced_targets_c" if reduced else "coherent_targets_c"
    fn = getattr(lib, symbol, None) if available else None
    if fn is None:
        return _coherent_targets(*args, cap, reduced)
    out = np.empty(nq, np.int32)
    pointers = [a.ctypes.data for a in args]
    status = fn(
        nq, *pointers[:3], nt, *pointers[3:], cap, int(min(n_threads, nq)),
        out.ctypes.data,
    )
    if status:
        raise MemoryError("Cannot allocate secondary search workspace")
    return out


def _gather(flat, offsets, lengths):
    """Copy selected intervals once, without JIT startup or a list of slices."""
    result = np.empty(lengths.sum(), np.uint8)
    src, dst = memoryview(flat), memoryview(result)
    pos = 0
    for start, n in zip(offsets, lengths):
        start, n = int(start), int(n)
        dst[pos:pos+n] = src[start:start+n]
        pos += n
    return result


def search_missing(query, target, matrix_name, n_threads, *, reduced_codes=None):
    """Score proposals, retaining local query IDs and the full target search space."""
    chosen = coherent_targets(query, target, n_threads, reduced_codes=reduced_codes)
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
