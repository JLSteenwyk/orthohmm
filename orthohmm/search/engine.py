"""Search engine orchestrator.

Ties together pre-filtering, profile construction, Viterbi scoring,
and approximate E-value filtering into the built-in sequence-search engine.
Replacing the phmmer subprocess does not imply identical scoring, calibrated
significance or sensitivity to phmmer.
"""

import itertools
import multiprocessing
import os
import sys
from dataclasses import dataclass, field
from typing import Dict, List, Tuple

import numpy as np

from .matrices import get_matrix, get_background_freqs, get_ka_params
from .sequences import SequenceStore, SpeciesSequences
from .profile import build_profiles_batch
from .prefilter import prefilter_candidates, prepare_kmer_index, union_candidate_sets
from .viterbi import (
    batch_viterbi_score, batch_viterbi_c, batch_viterbi_multipair_c,
    is_c_available,
)
try:
    from .viterbi_cuda_ctypes import is_cuda_available, batch_viterbi_cuda
except Exception:  # CUDA build optional
    def is_cuda_available():
        return False
    batch_viterbi_cuda = None
from .evalue import batch_estimate_evalues, multiple_database_evalues


@dataclass
class SpeciesPairResults:
    """Search results for one species pair (queries from A, targets from B)."""
    query_species: str
    target_species: str
    target_names: np.ndarray   # U50 string array
    query_names: np.ndarray    # U50 string array
    evalues: np.ndarray        # float64
    scores: np.ndarray         # float64
    candidate_count: int = 0


@dataclass
class IndexedSpeciesPairResults:
    """Compact local-index results for one directed species comparison."""

    query_species: str
    target_species: str
    target_indices: np.ndarray  # int32 local indices in target species
    query_indices: np.ndarray   # int32 local indices in query species
    evalues: np.ndarray         # float64
    scores: np.ndarray          # float64
    candidate_count: int = 0


@dataclass
class IndexedSearchResults:
    """All species-pair results plus one gene-name table per species."""

    pair_results: Dict[Tuple[str, str], IndexedSpeciesPairResults]
    species_ids: Dict[str, List[str]]

    def get(self, key, default=None):
        return self.pair_results.get(key, default)

    def values(self):
        return self.pair_results.values()

    def items(self):
        return self.pair_results.items()


def _adaptive_max_candidates(query_species, target_species, kmer_k, min_total_hits,
                             use_reduced_alphabet, base_mc=20,
                             prepared_index=None):
    """Determine max_candidates based on k-mer coverage between species.

    Runs a lightweight Phase A probe (no extension scoring) to measure
    what fraction of queries share enough k-mers with the target database.
    Close species → high coverage → low mc. Distant → low coverage → high mc.
    """
    N = query_species.num_sequences
    if N == 0:
        return base_mc * 10, 0.0
    from .prefilter import REDUCED_ALPHA, _remap_flat
    from numba import int32

    if use_reduced_alphabet:
        query_flat = _remap_flat(query_species.flat_sequences, REDUCED_ALPHA,
                                 len(query_species.flat_sequences))
    else:
        query_flat = query_species.flat_sequences

    if prepared_index is None or prepared_index.kmer_entries.dtype == np.uint16:
        prepared_index = prepare_kmer_index(
            target_species,
            k=kmer_k,
            use_reduced_alphabet=use_reduced_alphabet,
        )
    alpha_size = prepared_index.alpha_size
    kmer_offsets = prepared_index.kmer_offsets
    kmer_entries = prepared_index.kmer_entries
    kmer_freqs = prepared_index.kmer_freqs
    freq_thresh = prepared_index.freq_threshold

    # Quick probe: count how many queries have >= min_total_hits k-mer matches
    # Use the Numba Phase A on a sample of queries for speed
    from .prefilter import _score_query_two_stage
    sample_size = min(N, 500)
    step = max(1, N // sample_size)
    sample_indices = range(0, N, step)

    queries_with_cands = 0
    for qi in sample_indices:
        q_off = int(query_species.offsets[qi])
        q_len = int(query_species.lengths[qi])
        q_seq = query_flat[q_off:q_off + q_len]
        cids, _ = _score_query_two_stage(
            q_seq, int32(q_len), int32(kmer_k), int32(alpha_size),
            kmer_offsets, kmer_entries, kmer_freqs, int32(freq_thresh),
            int32(target_species.num_sequences), int32(min_total_hits),
            int32(1), int32(10),
        )
        if len(cids) > 0:
            queries_with_cands += 1

    coverage = queries_with_cands / len(sample_indices)

    if coverage > 0.8:
        mc = base_mc            # close species (e.g., human-chimp)
    elif coverage > 0.5:
        mc = base_mc * 3        # moderate (e.g., human-mouse)
    elif coverage > 0.2:
        mc = base_mc * 5        # distant (e.g., human-zebrafish)
    else:
        mc = base_mc * 10       # very distant (e.g., human-worm)

    return mc, coverage


def search_species_pair_indexed(
    query_species: SpeciesSequences,
    target_species: SpeciesSequences,
    matrix_name: str,
    band_width: int = 64,
    kmer_k: int = 4,
    use_reduced_alphabet: bool = False,
    min_total_hits: int = 4,
    min_diag_hits: int = 1,
    diag_bin_width: int = 10,
    max_candidates_per_query: int = 0,
    n_threads: int = 4,
    prepared_index=None,
    prefilter_phase_a_topk: int = 5000,
    candidate_policy: str = "single",
) -> IndexedSpeciesPairResults:
    """Execute profile HMM search for one species pair.

    Steps:
      1. Pre-filter candidates (adaptive mc based on species distance)
      2. Build profiles for all queries
      3. Batch Viterbi scoring on candidate pairs
      4. Compute E-values
      5. Return results

    If max_candidates_per_query=0 (default), mc is determined adaptively
    based on k-mer coverage between the species pair.
    Protected union requires a fixed cap and unions min4/min1 prefilters
    before the single HMM pass, without truncating the combined candidates.
    """
    from ..accuracy import resolve_search_candidate_policy
    candidate_policy = resolve_search_candidate_policy(candidate_policy,
        min_total_hits=min_total_hits, max_candidates_per_query=max_candidates_per_query)
    sub_matrix = get_matrix(matrix_name)
    bg_freqs = get_background_freqs(matrix_name)
    lam, K = get_ka_params(matrix_name)

    N_query = query_species.num_sequences
    N_target = target_species.num_sequences

    if N_query == 0 or N_target == 0:
        return IndexedSpeciesPairResults(
            query_species=query_species.species_file,
            target_species=target_species.species_file,
            target_indices=np.empty(0, dtype=np.int32),
            query_indices=np.empty(0, dtype=np.int32),
            evalues=np.empty(0, dtype=np.float64),
            scores=np.empty(0, dtype=np.float64),
            candidate_count=0,
        )

    if prepared_index is None:
        prepared_index = prepare_kmer_index(
            target_species,
            k=kmer_k,
            use_reduced_alphabet=use_reduced_alphabet,
            target_only=max_candidates_per_query > 0,
        )

    # Step 1: Determine adaptive mc if not specified
    if max_candidates_per_query <= 0:
        adaptive_mc, coverage = _adaptive_max_candidates(
            query_species, target_species, kmer_k, min_total_hits,
            use_reduced_alphabet, prepared_index=prepared_index,
        )
        max_candidates_per_query = max(adaptive_mc, 20)

    # Step 2: Pre-filter candidates using k-mer index + extension re-ranking
    cand_ids, cand_offsets = prefilter_candidates(
        query_species, target_species,
        k=kmer_k,
        use_reduced_alphabet=use_reduced_alphabet,
        min_total_hits=min_total_hits,
        min_diag_hits=min_diag_hits,
        diag_bin_width=diag_bin_width,
        max_candidates_per_query=max_candidates_per_query,
        n_threads=n_threads,
        sub_matrix=sub_matrix,
        prepared_index=prepared_index,
        phase_a_topk=prefilter_phase_a_topk,
    )
    if candidate_policy == "protected_union":
        relaxed_ids, relaxed_offsets = prefilter_candidates(
            query_species, target_species,
            k=kmer_k,
            use_reduced_alphabet=use_reduced_alphabet,
            min_total_hits=1,
            min_diag_hits=min_diag_hits,
            diag_bin_width=diag_bin_width,
            max_candidates_per_query=max_candidates_per_query,
            n_threads=n_threads,
            sub_matrix=sub_matrix,
            prepared_index=prepared_index,
            phase_a_topk=prefilter_phase_a_topk,
        )
        cand_ids, cand_offsets = union_candidate_sets(cand_ids, cand_offsets,
            relaxed_ids, relaxed_offsets, N_target, max_candidates_per_query)
    del prepared_index

    return _score_candidates(
        query_species, target_species, cand_ids, cand_offsets, sub_matrix, bg_freqs,
        lam, K, band_width, n_threads,
    )


def _score_candidates(query_species, target_species, cand_ids, cand_offsets, sub_matrix,
                      bg_freqs, lam, K, band_width, n_threads, *, use_gpu=None,
                      database_sizes=None):
    """Score a CSR list of candidates with the same calibration in both searches."""
    N_query = query_species.num_sequences
    if len(cand_ids) == 0:
        return IndexedSpeciesPairResults(
            query_species=query_species.species_file,
            target_species=target_species.species_file,
            target_indices=np.empty(0, dtype=np.int32),
            query_indices=np.empty(0, dtype=np.int32),
            evalues=np.empty(0, dtype=np.float64),
            scores=np.empty(0, dtype=np.float64),
            candidate_count=0,
        )

    query_ids = np.repeat(np.arange(N_query, dtype=np.int32), np.diff(cand_offsets))
    target_ids = np.asarray(cand_ids, dtype=np.int32)
    scores = np.empty(len(cand_ids), dtype=np.int32)
    if use_gpu is None:
        use_gpu = is_cuda_available()
    for first, end in _query_blocks(query_species, cand_offsets, use_gpu):
        span = slice(cand_offsets[first], cand_offsets[end])
        if span.start == span.stop:
            continue
        query = query_species
        if first or end != N_query:
            start = query_species.offsets[first]
            stop = query_species.offsets[end-1] + query_species.lengths[end-1]
            query = SpeciesSequences(
                query_species.species_file, query_species.ids[first:end],
                query_species.flat_sequences[start:stop],
                query_species.offsets[first:end] - start, query_species.lengths[first:end],
            )
        pairs = np.column_stack((query_ids[span] - first, target_ids[span]))
        scores[span] = _score_block(query, target_species, pairs, sub_matrix, bg_freqs,
                                    band_width, n_threads, use_gpu)
        del pairs

    # Step 4: Compute E-values
    query_lens_for_pairs = query_species.lengths[query_ids]
    if database_sizes is None:
        evalues = batch_estimate_evalues(
            scores, query_lens_for_pairs, int(target_species.lengths.sum()), lam, K,
        )
    else:
        if len(database_sizes) != target_species.num_sequences:
            raise ValueError("Expected a database size per target")
        evalues = multiple_database_evalues(
            scores, query_lens_for_pairs, target_ids, database_sizes, lam, K,
        )

    # Step 5: Geometric-mean length normalization divides each Viterbi raw score by
    # sqrt(L_q * L_t). This matches the bacterial-scaling driver and the
    # OrthoBench paper benchmarks. Downstream helpers (helpers.process_pair_
    # edge_thresholds, helpers.process_pair_network_edges) skip their
    # length-correction step when these search results are present, so the
    # normalization is applied exactly once.
    target_lens_for_pairs = target_species.lengths[target_ids].astype(np.float64)
    norm_denom = np.sqrt(query_lens_for_pairs.astype(np.float64) * target_lens_for_pairs)
    norm_denom = np.where(norm_denom == 0, 1.0, norm_denom)
    normalized_scores = scores.astype(np.float64) / norm_denom

    return IndexedSpeciesPairResults(
        query_species=query_species.species_file,
        target_species=target_species.species_file,
        target_indices=target_ids,
        query_indices=query_ids,
        evalues=evalues,
        scores=normalized_scores,
        candidate_count=len(cand_ids),
    )


# About 40 MiB of int8 emissions per worker, plus sorting workspace.
# A single oversized query is always kept intact.
_BLOCK_RESIDUES = 1 << 21
_BLOCK_PAIRS = 1 << 19


def _query_blocks(query, candidate_offsets, use_gpu):
    """Bound temporary CPU profiles and sorting space without splitting a query."""
    n = query.num_sequences
    if use_gpu or (len(query.flat_sequences) <= _BLOCK_RESIDUES and
                   candidate_offsets[-1] <= _BLOCK_PAIRS):
        yield 0, n
        return
    ends = query.offsets + query.lengths
    if not np.array_equal(ends[:-1], query.offsets[1:]):
        # Callers may supply a noncontiguous selection from a larger database.
        yield 0, n
        return
    first = 0
    while first < n:
        by_length = np.searchsorted(ends, query.offsets[first] + _BLOCK_RESIDUES, side="right")
        by_pairs = np.searchsorted(candidate_offsets, candidate_offsets[first] + _BLOCK_PAIRS,
                                   side="right") - 1
        end = int(max(first + 1, min(by_length, by_pairs)))
        yield first, end
        first = end


def _score_block(query_species, target_species, pairs, sub_matrix, bg_freqs,
                 band_width, n_threads, use_gpu):
    # Build only the profiles needed for this slice.
    flat_match_emit, insert_emit, transitions, profile_offsets, profile_lengths = \
        build_profiles_batch(query_species, sub_matrix, bg_freqs)

    # Step 3: Batch Viterbi scoring. Routing strategy:
    #   - Pairs whose target length T <= CUDA_T_MAX go to the GPU (if
    #     available) — ~2.4x faster than CPU multipair.
    #   - Pairs with T > CUDA_T_MAX can't fit in shared memory, so they
    #     go to the CPU multipair kernel.
    #   - If CUDA isn't available, everything goes to multipair AVX2.
    #   - If AVX2 isn't available either, fall back to scalar C then Numba.
    # The partition means one very long protein can't force the whole
    # batch to the slower path.
    CUDA_T_MAX = 1998  # kernel shared-memory cap
    scores = np.empty(len(pairs), dtype=np.int32)

    # Determine per-pair target lengths and partition into GPU-eligible / CPU-only
    if use_gpu:
        pair_t_lens = target_species.lengths[pairs[:, 1]]
        gpu_mask = pair_t_lens <= CUDA_T_MAX
    else:
        gpu_mask = np.zeros(len(pairs), dtype=bool)

    n_gpu = int(gpu_mask.sum())
    n_cpu = len(pairs) - n_gpu

    def _run_cpu(sub_pairs):
        """CPU fallback: multipair AVX2, then scalar C, then Numba."""
        if not is_c_available():
            return batch_viterbi_score(
                flat_match_emit, insert_emit, transitions,
                profile_offsets, profile_lengths,
                target_species.flat_sequences, target_species.offsets,
                target_species.lengths, sub_pairs, band_width,
            )
        try:
            return batch_viterbi_multipair_c(
                flat_match_emit, insert_emit, transitions,
                profile_offsets, profile_lengths,
                target_species.flat_sequences, target_species.offsets,
                target_species.lengths, sub_pairs, band_width,
                n_threads=n_threads,
            )
        except RuntimeError:
            return batch_viterbi_c(
                flat_match_emit, insert_emit, transitions,
                profile_offsets, profile_lengths,
                target_species.flat_sequences, target_species.offsets,
                target_species.lengths, sub_pairs, band_width,
                n_threads=n_threads,
            )

    if n_gpu > 0:
        gpu_pairs = pairs[gpu_mask]
        try:
            gpu_scores = batch_viterbi_cuda(
                flat_match_emit, insert_emit, transitions,
                profile_offsets, profile_lengths,
                target_species.flat_sequences, target_species.offsets,
                target_species.lengths, gpu_pairs, band_width,
            ).astype(np.int32)
            scores[gpu_mask] = gpu_scores
        except RuntimeError:
            # GPU failed — route all pairs to CPU
            n_gpu = 0
            n_cpu = len(pairs)

    if n_cpu > 0 and n_gpu > 0:
        # Some pairs still need CPU processing (long targets)
        cpu_pairs = pairs[~gpu_mask]
        scores[~gpu_mask] = _run_cpu(cpu_pairs)
    elif n_cpu > 0 and n_gpu == 0:
        # No eligible GPU pairs, CUDA unavailable, or a failed GPU batch.
        scores = _run_cpu(pairs)

    return scores


def search_species_pair(
    query_species: SpeciesSequences,
    target_species: SpeciesSequences,
    matrix_name: str,
    band_width: int = 64,
    kmer_k: int = 4,
    use_reduced_alphabet: bool = False,
    min_total_hits: int = 4,
    min_diag_hits: int = 1,
    diag_bin_width: int = 10,
    max_candidates_per_query: int = 0,
    n_threads: int = 4,
    candidate_policy: str = "single",
) -> SpeciesPairResults:
    """Public name-based wrapper around the compact indexed search path."""
    indexed = search_species_pair_indexed(
        query_species=query_species,
        target_species=target_species,
        matrix_name=matrix_name,
        band_width=band_width,
        kmer_k=kmer_k,
        use_reduced_alphabet=use_reduced_alphabet,
        min_total_hits=min_total_hits,
        min_diag_hits=min_diag_hits,
        diag_bin_width=diag_bin_width,
        max_candidates_per_query=max_candidates_per_query,
        n_threads=n_threads,
        **({"candidate_policy": candidate_policy} if candidate_policy != "single" else {}),
    )
    return SpeciesPairResults(
        query_species=indexed.query_species,
        target_species=indexed.target_species,
        target_names=np.asarray(target_species.ids, dtype="U50")[
            indexed.target_indices
        ],
        query_names=np.asarray(query_species.ids, dtype="U50")[
            indexed.query_indices
        ],
        evalues=indexed.evalues,
        scores=indexed.scores,
        candidate_count=indexed.candidate_count,
    )


def _filter_significant(r: SpeciesPairResults,
                        evalue_threshold: float) -> SpeciesPairResults:
    """Keep only hits with evalue < threshold. Reduces IPC payload ~20x.

    The prefilter emits up to max_candidates_per_query targets per query;
    most of those are not homologs and end up with evalue >> 1e-4. Pickling
    them back to the parent process is wasted bandwidth and RAM — the
    downstream code drops them anyway when it applies the same threshold.
    """
    mask = r.evalues < evalue_threshold
    if mask.all():
        return r
    return SpeciesPairResults(
        query_species=r.query_species,
        target_species=r.target_species,
        target_names=r.target_names[mask],
        query_names=r.query_names[mask],
        evalues=r.evalues[mask],
        scores=r.scores[mask],
        candidate_count=r.candidate_count,
    )


def _filter_significant_indexed(
    r: IndexedSpeciesPairResults,
    evalue_threshold: float,
) -> IndexedSpeciesPairResults:
    """Filter compact results before returning them over multiprocessing IPC."""
    mask = r.evalues < evalue_threshold
    if mask.all():
        return r
    return IndexedSpeciesPairResults(
        query_species=r.query_species,
        target_species=r.target_species,
        target_indices=r.target_indices[mask],
        query_indices=r.query_indices[mask],
        evalues=r.evalues[mask],
        scores=r.scores[mask],
        candidate_count=r.candidate_count,
    )


def _search_pair_worker(args):
    """Worker function for one directed species comparison."""
    from ..accuracy import resolve_search_min_total_hits, resolve_search_candidate_policy
    if len(args) not in (9, 10, 11):
        raise ValueError("Search worker requires nine default, ten threshold or eleven policy arguments")
    min_total_hits = resolve_search_min_total_hits(args[9] if len(args) >= 10 else 4)
    (query_file, target_file, fasta_directory,
     matrix_name, band_width, kmer_k, max_candidates_per_query,
     evalue_threshold, n_threads) = args[:9]
    candidate_policy = resolve_search_candidate_policy(args[10] if len(args) == 11 else "single",
        min_total_hits=min_total_hits, max_candidates_per_query=max_candidates_per_query)

    os.environ["OMP_NUM_THREADS"] = str(n_threads)
    try:
        import numba
        numba.set_num_threads(n_threads)
    except (ImportError, ValueError):
        pass

    query_sp = SpeciesSequences.from_fasta(
        f"{fasta_directory}/{query_file}", query_file
    )
    target_sp = SpeciesSequences.from_fasta(
        f"{fasta_directory}/{target_file}", target_file
    )
    r = search_species_pair_indexed(
        query_sp,
        target_sp,
        matrix_name,
        band_width=band_width,
        kmer_k=kmer_k,
        max_candidates_per_query=max_candidates_per_query,
        n_threads=n_threads,
        **({"min_total_hits": min_total_hits} if min_total_hits != 4 else {}),
        **({"candidate_policy": candidate_policy} if candidate_policy != "single" else {}),
    )
    species_ids = query_sp.ids if query_file == target_file else None
    return _filter_significant_indexed(r, evalue_threshold), species_ids


def resolve_parallelism(
    cpu_budget: int,
    total_tasks: int,
    threads_per_worker: int = 8,
) -> Tuple[int, int]:
    """Resolve process and OpenMP counts within a total CPU budget."""
    if cpu_budget < 1:
        raise ValueError("cpu_budget must be at least 1")
    if total_tasks < 1:
        return 0, 0
    threads = max(1, min(int(threads_per_worker), cpu_budget))
    workers = max(1, min(total_tasks, cpu_budget // threads))
    return workers, threads


def execute_builtin_search(
    files: List[str],
    fasta_directory: str,
    output_directory: str,
    cpu: int,
    substitution_matrix,
    band_width: int = 64,
    kmer_k: int = 5,
    evalue_threshold: float = 1e-4,
    threads_per_worker: int = 8,
    max_candidates_per_query: int = 0,
    min_total_hits: int = 4,
    candidate_policy: str = "single",
) -> IndexedSearchResults:
    """Replace execute_phmmer_search with built-in search engine.

    Parameters
    ----------
    files : list of FASTA filenames
    fasta_directory : path to directory containing FASTA files
    output_directory : path for working results
    cpu : number of parallel workers
    substitution_matrix : SubstitutionMatrix enum value
    band_width : Viterbi band width
    kmer_k : k-mer size for pre-filtering
    max_candidates_per_query : fixed candidate cap, or 0 for adaptive

    Returns
    -------
    dict mapping (query_file, target_file) -> SpeciesPairResults
    """
    from ..accuracy import resolve_search_min_total_hits, resolve_search_candidate_policy
    min_total_hits = resolve_search_min_total_hits(min_total_hits)
    candidate_policy = resolve_search_candidate_policy(candidate_policy,
        min_total_hits=min_total_hits, max_candidates_per_query=max_candidates_per_query)
    matrix_name = substitution_matrix.value
    file_pairs = list(itertools.product(files, repeat=2))
    total_tasks = len(file_pairs)
    results = {}
    ids_by_species = {}
    if total_tasks == 0:
        return IndexedSearchResults(results, ids_by_species)
    workers, worker_threads = resolve_parallelism(
        cpu, total_tasks, threads_per_worker
    )

    # Workers filter hits by evalue before IPC, keeping payloads small.
    worker_args = [
        (query, target, fasta_directory, matrix_name, band_width, kmer_k,
         max_candidates_per_query, evalue_threshold, worker_threads)
        + ((min_total_hits, candidate_policy) if candidate_policy != "single"
           else (min_total_hits,) if min_total_hits != 4 else ())
        for query, target in file_pairs
    ]

    # Drain as-completed instead of holding all AsyncResults — lets the OS
    # reclaim each worker's pickled payload as soon as the parent has it.
    pool = multiprocessing.Pool(processes=workers)
    completed = 0
    try:
        for r, species_ids in pool.imap_unordered(
            _search_pair_worker, worker_args, chunksize=1,
        ):
            results[(r.query_species, r.target_species)] = r
            if species_ids is not None:
                ids_by_species[r.query_species] = species_ids
            completed += 1
            progress = (completed / total_tasks) * 100
            sys.stdout.write(f"\r          {progress:.2f}% complete")
            sys.stdout.flush()
    finally:
        pool.close()
        pool.join()
    sys.stdout.write("\n")

    return IndexedSearchResults(results, ids_by_species)


def results_to_phmmer_format(
    results: SpeciesPairResults,
    evalue_threshold: float,
) -> np.ndarray:
    """Convert search results to the same structured array format
    that read_and_filter_phmmer_output returns.

    Returns numpy array with dtype:
      [("target_name", "U50"), ("query_name", "U50"),
       ("evalue", float), ("score", float)]
    """
    if len(results.scores) == 0:
        dtype = [
            ("target_name", "U50"),
            ("query_name", "U50"),
            ("evalue", float),
            ("score", float),
        ]
        return np.array([], dtype=dtype)

    # Filter by evalue
    mask = results.evalues < evalue_threshold

    n = mask.sum()
    dtype = [
        ("target_name", "U50"),
        ("query_name", "U50"),
        ("evalue", float),
        ("score", float),
    ]
    out = np.empty(n, dtype=dtype)
    out["target_name"] = results.target_names[mask]
    out["query_name"] = results.query_names[mask]
    out["evalue"] = results.evalues[mask]
    out["score"] = results.scores[mask]

    return out


def indexed_results_to_phmmer_format(
    results: IndexedSpeciesPairResults,
    query_ids: List[str],
    target_ids: List[str],
    evalue_threshold: float,
) -> np.ndarray:
    """Materialize names for one compact pair only when legacy logic needs it."""
    dtype = [
        ("target_name", "U50"),
        ("query_name", "U50"),
        ("evalue", float),
        ("score", float),
    ]
    if len(results.scores) == 0:
        return np.array([], dtype=dtype)
    mask = results.evalues < evalue_threshold
    out = np.empty(int(mask.sum()), dtype=dtype)
    out["target_name"] = np.asarray(target_ids, dtype="U50")[
        results.target_indices[mask]
    ]
    out["query_name"] = np.asarray(query_ids, dtype="U50")[
        results.query_indices[mask]
    ]
    out["evalue"] = results.evalues[mask]
    out["score"] = results.scores[mask]
    return out
