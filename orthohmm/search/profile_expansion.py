"""Strict MSA-profile expansion for high-sensitivity orthogroup inference."""

from __future__ import annotations

import multiprocessing
import os
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, ThreadPoolExecutor, wait
from dataclasses import dataclass
from typing import Collection, Mapping, Sequence

import numpy as np

from ..accuracy import deduplicate_undirected_edges
from ..helpers import IndexedEdges
from .evalue import batch_estimate_evalues
from .matrices import (
    ALPHABET,
    get_background_freqs,
    get_ka_params,
    get_matrix,
)
from .msa_profile import MSAProfile, build_msa_profile
from .msa_center_star import validate_profile_projection_policy, validate_profile_projection_combination
from .sequence_weights import validate_profile_sequence_weighting
from .prefilter import prefilter_candidates
from .sequences import SequenceStore, SpeciesSequences
from .viterbi import (
    batch_viterbi_c,
    batch_viterbi_multipair_c,
    batch_viterbi_score,
    is_c_available,
)

try:
    from .viterbi_cuda_ctypes import is_cuda_available, batch_viterbi_cuda
except Exception:  # pragma: no cover - CUDA is optional
    def is_cuda_available():
        return False

    batch_viterbi_cuda = None


@dataclass(frozen=True)
class ProfileHits:
    """Significant gene-to-MSA-profile scores using global integer IDs."""

    profile_cluster_ids: np.ndarray
    gene_ids: np.ndarray
    scores: np.ndarray
    evalues: np.ndarray
    candidate_count: int


@dataclass(frozen=True)
class ProfileExpansionResult:
    """Strict profile edges and counts used by benchmark provenance."""

    edges: IndexedEdges
    profiles_built: int
    profile_candidates: int
    significant_profile_hits: int
    calibrated_profiles: int = 0
    profile_effective_counts: tuple[tuple[int, float], ...] = ()
    alignment_evidence: tuple[dict, ...] = ()
    alignment_profiles: tuple[tuple[int, tuple[str, ...]], ...] = ()
    profile_construction_policies: tuple[dict, ...] = ()


def load_global_sequence_database(
    fasta_directory: str,
    files: Sequence[str],
    gene_names: Sequence[str],
) -> SpeciesSequences:
    """Load input FASTAs into one sequence database aligned to the gene table."""
    store = SequenceStore.from_fasta_directory(fasta_directory, list(files))
    sequence_by_id = {}
    for filename in files:
        species = store.species[filename]
        for index, gene in enumerate(species.ids):
            gene = str(gene)
            if gene in sequence_by_id:
                raise ValueError(f"duplicate gene ID across FASTA files: {gene}")
            sequence_by_id[gene] = species.get_sequence(index)
    missing = [gene for gene in gene_names if gene not in sequence_by_id]
    if missing or len(sequence_by_id) != len(gene_names):
        raise ValueError("FASTA sequences do not match the global gene table")
    ids = list(gene_names)
    sequences = [sequence_by_id[gene] for gene in ids]
    lengths = np.fromiter(
        (len(sequence) for sequence in sequences),
        dtype=np.int32,
        count=len(sequences),
    )
    offsets = np.zeros(len(sequences), dtype=np.int64)
    if len(sequences) > 1:
        offsets[1:] = np.cumsum(lengths[:-1], dtype=np.int64)
    flat = (
        np.concatenate(sequences).astype(np.uint8, copy=False)
        if sequences
        else np.empty(0, dtype=np.uint8)
    )
    return SpeciesSequences("all_genes", ids, flat, offsets, lengths)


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


def _execute_profile_build_tasks(tasks, task_count: int, cpu: int):
    """Build a bounded stream of profiles serially or with spawn workers."""
    task_iter = iter(tasks)
    profiles = {}
    workers = max(1, min(int(cpu), task_count)) if task_count else 1
    if workers == 1:
        for task in task_iter:
            cluster_id, profile = _build_profile_worker(task)
            if profile is not None:
                profiles[cluster_id] = profile
        return profiles

    max_pending = workers * 2
    context = multiprocessing.get_context("spawn")
    with ProcessPoolExecutor(
        max_workers=workers,
        mp_context=context,
    ) as executor:
        pending = {
            executor.submit(_build_profile_worker, next(task_iter))
            for _ in range(min(max_pending, task_count))
        }
        while pending:
            completed, pending = wait(
                pending, return_when=FIRST_COMPLETED
            )
            for future in completed:
                cluster_id, profile = future.result()
                if profile is not None:
                    profiles[cluster_id] = profile
                try:
                    task = next(task_iter)
                except StopIteration:
                    continue
                pending.add(executor.submit(_build_profile_worker, task))
    return profiles


def build_cluster_profiles(
    clusters: Sequence[Sequence[int]],
    gene_names: Sequence[str],
    sequence_database: SpeciesSequences,
    matrix_name: str,
    cpu: int,
    min_cluster_size: int = 3,
    max_cluster_size: int = 200,
    gene_to_species=None,
    min_species_count: int = 1,
    sequence_weighting: str = "none",
    projection_policy: str = "legacy",
) -> dict[int, MSAProfile]:
    """Build center-star MSA profiles for informative cluster sizes."""
    validate_profile_sequence_weighting(sequence_weighting)
    validate_profile_projection_policy(projection_policy)
    if sequence_weighting == "species_henikoff_cluster" and gene_to_species is None:
        raise ValueError("gene_to_species is required for species profile weighting")
    if min_species_count < 1:
        raise ValueError("min_species_count must be >= 1")
    if min_species_count > 1 and gene_to_species is None:
        raise ValueError(
            "gene_to_species is required when min_species_count > 1"
        )
    species = (
        np.asarray(gene_to_species, dtype=np.int32)
        if gene_to_species is not None
        else None
    )
    if species is not None and len(species) != len(gene_names):
        raise ValueError("gene_to_species must match gene_names")
    sub_matrix = get_matrix(matrix_name)
    background = get_background_freqs(matrix_name)
    cluster_ids = [
        cluster_id
        for cluster_id, cluster in enumerate(clusters)
        if min_cluster_size <= len(cluster) <= max_cluster_size
        and (
            min_species_count == 1
            or len(np.unique(species[np.asarray(cluster, dtype=np.int32)]))
            >= min_species_count
        )
    ]

    def tasks():
        for cluster_id in cluster_ids:
            cluster = clusters[cluster_id]
            member_ids = [gene_names[int(gene)] for gene in cluster]
            sequences = [
                sequence_database.get_sequence(int(gene)) for gene in cluster
            ]
            task = (
                cluster_id, member_ids, sequences, sub_matrix, background
            )
            options = {}
            if sequence_weighting != "none":
                options["sequence_weighting"] = sequence_weighting
                if sequence_weighting == "species_henikoff_cluster":
                    options["species"] = [int(species[int(gene)]) for gene in cluster]
            if projection_policy != "legacy":
                options["projection_policy"] = projection_policy
            if options:
                task += (options,)
            yield task

    return _execute_profile_build_tasks(tasks(), len(cluster_ids), cpu)


def select_single_copy_profile_ids(
    profiles: Mapping[int, MSAProfile],
    clusters: Sequence[Sequence[int]],
    gene_to_species,
) -> set[int]:
    """Return profiles whose source cluster has at most one gene per species."""
    if gene_to_species is None:
        raise ValueError("gene_to_species is required for single-copy profiles")
    species = np.asarray(gene_to_species, dtype=np.int32)
    selected = set()
    for profile_id in profiles:
        cluster = np.asarray(clusters[int(profile_id)], dtype=np.int32)
        if len(cluster) and len(np.unique(species[cluster])) == len(cluster):
            selected.add(int(profile_id))
    return selected


def _pack_profiles(profiles: Mapping[int, MSAProfile]):
    profile_ids = np.asarray(sorted(profiles), dtype=np.int32)
    if len(profile_ids) == 0:
        return profile_ids, None
    lengths = np.fromiter(
        (profiles[int(profile_id)].length for profile_id in profile_ids),
        dtype=np.int32,
        count=len(profile_ids),
    )
    offsets = np.zeros(len(profile_ids), dtype=np.int64)
    if len(profile_ids) > 1:
        offsets[1:] = np.cumsum(lengths[:-1], dtype=np.int64)
    flat_emissions = np.vstack([
        profiles[int(profile_id)].match_emissions
        for profile_id in profile_ids
    ]).astype(np.int8, copy=False)
    consensus = np.concatenate([
        profiles[int(profile_id)].consensus for profile_id in profile_ids
    ]).astype(np.uint8, copy=False)
    first = profiles[int(profile_ids[0])]
    packed = (
        lengths,
        offsets,
        flat_emissions,
        consensus,
        first.insert_emissions,
        first.transitions,
    )
    return profile_ids, packed


def _score_profile_pairs(
    flat_emissions,
    insert_emissions,
    transitions,
    profile_offsets,
    profile_lengths,
    sequence_database,
    pairs,
    band_width,
    cpu,
):
    """Route profile pairs through CUDA, AVX2, scalar C, or Numba."""
    def score_cpu(cpu_pairs):
        if not is_c_available():
            return batch_viterbi_score(
                flat_emissions,
                insert_emissions,
                transitions,
                profile_offsets,
                profile_lengths,
                sequence_database.flat_sequences,
                sequence_database.offsets,
                sequence_database.lengths,
                cpu_pairs,
                band_width,
            )
        try:
            return batch_viterbi_multipair_c(
                flat_emissions,
                insert_emissions,
                transitions,
                profile_offsets,
                profile_lengths,
                sequence_database.flat_sequences,
                sequence_database.offsets,
                sequence_database.lengths,
                cpu_pairs,
                band_width,
                n_threads=cpu,
            )
        except RuntimeError:
            return batch_viterbi_c(
                flat_emissions,
                insert_emissions,
                transitions,
                profile_offsets,
                profile_lengths,
                sequence_database.flat_sequences,
                sequence_database.offsets,
                sequence_database.lengths,
                cpu_pairs,
                band_width,
                n_threads=cpu,
            )

    scores = np.empty(len(pairs), dtype=np.int32)
    gpu_mask = np.zeros(len(pairs), dtype=bool)
    if is_cuda_available():
        gpu_mask = sequence_database.lengths[pairs[:, 1]] <= 1998
    if gpu_mask.any():
        try:
            scores[gpu_mask] = batch_viterbi_cuda(
                flat_emissions,
                insert_emissions,
                transitions,
                profile_offsets,
                profile_lengths,
                sequence_database.flat_sequences,
                sequence_database.offsets,
                sequence_database.lengths,
                pairs[gpu_mask],
                band_width,
            )
        except RuntimeError:
            gpu_mask.fill(False)
    if (~gpu_mask).any():
        scores[~gpu_mask] = score_cpu(pairs[~gpu_mask])
    return scores


def search_genes_against_profiles(
    profiles: Mapping[int, MSAProfile],
    sequence_database: SpeciesSequences,
    matrix_name: str,
    cpu: int,
    band_width: int = 64,
    kmer_k: int = 4,
    max_candidates_per_gene: int = 20,
    evalue_threshold: float = 1e-4,
) -> ProfileHits:
    """Prefilter and Viterbi-score all genes against MSA profiles."""
    profile_ids, packed = _pack_profiles(profiles)
    if packed is None:
        empty_i = np.empty(0, dtype=np.int32)
        empty_f = np.empty(0, dtype=np.float64)
        return ProfileHits(empty_i, empty_i.copy(), empty_f, empty_f.copy(), 0)
    (
        profile_lengths,
        profile_offsets,
        flat_emissions,
        consensus,
        insert_emissions,
        transitions,
    ) = packed
    profile_database = SpeciesSequences(
        "msa_profiles",
        [str(profile_id) for profile_id in profile_ids],
        consensus,
        profile_offsets,
        profile_lengths,
    )
    sub_matrix = get_matrix(matrix_name)
    candidate_profiles, candidate_offsets = prefilter_candidates(
        sequence_database,
        profile_database,
        k=kmer_k,
        use_reduced_alphabet=False,
        min_total_hits=4,
        min_diag_hits=1,
        max_candidates_per_query=max_candidates_per_gene,
        n_threads=cpu,
        sub_matrix=sub_matrix,
    )
    candidate_count = len(candidate_profiles)
    if candidate_count == 0:
        empty_i = np.empty(0, dtype=np.int32)
        empty_f = np.empty(0, dtype=np.float64)
        return ProfileHits(
            empty_i, empty_i.copy(), empty_f, empty_f.copy(), 0
        )

    gene_ids = np.repeat(
        np.arange(sequence_database.num_sequences, dtype=np.int32),
        np.diff(candidate_offsets),
    )
    pairs = np.column_stack((candidate_profiles, gene_ids)).astype(
        np.int32, copy=False
    )
    scores = _score_profile_pairs(
        flat_emissions,
        insert_emissions,
        transitions,
        profile_offsets,
        profile_lengths,
        sequence_database,
        pairs,
        band_width,
        cpu,
    )
    lam, k_parameter = get_ka_params(matrix_name)
    query_lengths = profile_lengths[pairs[:, 0]]
    evalues = batch_estimate_evalues(
        scores,
        query_lengths,
        int(sequence_database.lengths.sum()),
        lam,
        k_parameter,
    )
    significant = evalues < evalue_threshold
    return ProfileHits(
        profile_ids[pairs[significant, 0]],
        pairs[significant, 1].copy(),
        scores[significant].astype(np.float64),
        evalues[significant],
        candidate_count,
    )


def compute_profile_self_thresholds(
    profiles: Mapping[int, MSAProfile],
    gene_names: Sequence[str],
    sequence_database: SpeciesSequences,
    cpu: int,
    band_width: int = 64,
    matrix_name: str | None = None,
    calibrate_weakest_member: bool = False,
    calibration_profile_ids: Collection[int] | None = None,
) -> dict[int, float]:
    """Return member thresholds, optionally calibrated by one jackknife.

    The default reproduces the historical in-sample minimum.  Calibration
    rebuilds each profile without its weakest in-sample member, scores that
    member against the held-out profile, and keeps the lower score.  This
    removes profile-construction optimism without using benchmark labels.
    """
    if calibrate_weakest_member and not matrix_name:
        raise ValueError(
            "matrix_name is required for weakest-member calibration"
        )
    profile_ids, packed = _pack_profiles(profiles)
    if packed is None:
        return {}
    (
        profile_lengths,
        profile_offsets,
        flat_emissions,
        _consensus,
        insert_emissions,
        transitions,
    ) = packed
    gene_to_id = {gene: idx for idx, gene in enumerate(gene_names)}
    local_profile_ids = {int(profile_id): idx for idx, profile_id in enumerate(profile_ids)}
    pairs = []
    pair_clusters = []
    for profile_id in profile_ids:
        cluster_id = int(profile_id)
        for member in profiles[cluster_id].member_ids:
            gene_id = gene_to_id.get(member)
            if gene_id is not None:
                pairs.append((local_profile_ids[cluster_id], gene_id))
                pair_clusters.append(cluster_id)
    if not pairs:
        return {}
    pairs = np.asarray(pairs, dtype=np.int32)
    scores = _score_profile_pairs(
        flat_emissions,
        insert_emissions,
        transitions,
        profile_offsets,
        profile_lengths,
        sequence_database,
        pairs,
        band_width,
        cpu,
    )
    thresholds = {}
    weakest_members = {}
    for cluster_id, pair, score in zip(pair_clusters, pairs, scores):
        score = float(score)
        if score < thresholds.get(cluster_id, np.inf):
            thresholds[cluster_id] = score
            weakest_members[cluster_id] = int(pair[1])
    if not calibrate_weakest_member:
        return thresholds

    calibrated_ids = (
        set(int(profile_id) for profile_id in calibration_profile_ids)
        if calibration_profile_ids is not None
        else set(weakest_members)
    )
    calibrated_ids.intersection_update(weakest_members)
    if not calibrated_ids:
        return thresholds

    sub_matrix = get_matrix(matrix_name)
    background = get_background_freqs(matrix_name)

    def jackknife_tasks():
        for cluster_id in sorted(calibrated_ids):
            weakest_gene_id = weakest_members[cluster_id]
            weakest_name = gene_names[weakest_gene_id]
            retained_names = [
                member
                for member in profiles[cluster_id].member_ids
                if member != weakest_name
            ]
            if len(retained_names) < 2:
                continue
            retained_sequences = [
                sequence_database.get_sequence(gene_to_id[member])
                for member in retained_names
                if member in gene_to_id
            ]
            if len(retained_sequences) != len(retained_names):
                continue
            task = (
                cluster_id,
                retained_names,
                retained_sequences,
                sub_matrix,
                background,
            )
            original = profiles[cluster_id]
            options = {}
            if original.sequence_weighting != "none":
                options["sequence_weighting"] = original.sequence_weighting
                if original.sequence_weighting == "species_henikoff_cluster":
                    if original.member_species is None:
                        raise ValueError("Weighted jackknife profile lacks member species")
                    species_by_name = dict(zip(original.member_ids, original.member_species))
                    options["species"] = [species_by_name[name] for name in retained_names]
            if original.projection_policy != "legacy":
                options["projection_policy"] = original.projection_policy
            if options:
                task += (options,)
            yield task

    jackknife_cluster_ids = [
        cluster_id
        for cluster_id, weakest_gene_id in weakest_members.items()
        if cluster_id in calibrated_ids
        if len(profiles[cluster_id].member_ids) >= 3
        and gene_names[weakest_gene_id] in profiles[cluster_id].member_ids
    ]
    jackknife_profiles = _execute_profile_build_tasks(
        jackknife_tasks(), len(jackknife_cluster_ids), cpu
    )
    jackknife_ids, jackknife_packed = _pack_profiles(jackknife_profiles)
    if jackknife_packed is None:
        return thresholds
    (
        jackknife_lengths,
        jackknife_offsets,
        jackknife_emissions,
        _jackknife_consensus,
        jackknife_inserts,
        jackknife_transitions,
    ) = jackknife_packed
    jackknife_pairs = np.asarray([
        (local_profile_id, weakest_members[int(cluster_id)])
        for local_profile_id, cluster_id in enumerate(jackknife_ids)
    ], dtype=np.int32)
    jackknife_scores = _score_profile_pairs(
        jackknife_emissions,
        jackknife_inserts,
        jackknife_transitions,
        jackknife_offsets,
        jackknife_lengths,
        sequence_database,
        jackknife_pairs,
        band_width,
        cpu,
    )
    for cluster_id, score in zip(jackknife_ids, jackknife_scores):
        cluster_id = int(cluster_id)
        thresholds[cluster_id] = min(
            thresholds[cluster_id], float(score)
        )
    return thresholds


@dataclass(frozen=True)
class _ProfileAnchors:
    genes: np.ndarray
    profiles: np.ndarray
    members: np.ndarray
    anchor_scores: np.ndarray
    profile_scores: np.ndarray


def _empty_profile_anchors():
    return _ProfileAnchors(*(np.empty(0, dtype=np.int32) for _ in range(3)),
                           *(np.empty(0, dtype=np.float64) for _ in range(2)))


def _select_strict_profile_anchors(
    gene_names: Sequence[str],
    clusters: Sequence[Sequence[int]],
    profile_hits: ProfileHits,
    self_thresholds: Mapping[int, float],
    hit_queries,
    hit_targets,
    hit_scores,
) -> _ProfileAnchors:
    """Preserve the original best-profile and sequence-anchor selection."""
    n_genes = len(gene_names)
    cluster_by_gene = np.full(n_genes, -1, dtype=np.int32)
    member_rank = np.full(n_genes, np.iinfo(np.int32).max, dtype=np.int32)
    for cluster_id, cluster in enumerate(clusters):
        members = np.asarray(cluster, dtype=np.int32)
        cluster_by_gene[members] = cluster_id
        member_rank[members] = np.arange(len(members), dtype=np.int32)

    profile_ids = np.asarray(profile_hits.profile_cluster_ids, dtype=np.int32)
    candidate_genes = np.asarray(profile_hits.gene_ids, dtype=np.int32)
    profile_scores = np.asarray(profile_hits.scores, dtype=np.float64)
    if len(profile_ids) == 0:
        return _empty_profile_anchors()
    thresholds = np.fromiter(
        (self_thresholds.get(int(profile_id), np.inf) for profile_id in profile_ids),
        dtype=np.float64,
        count=len(profile_ids),
    )
    eligible = (
        (cluster_by_gene[candidate_genes] != profile_ids)
        & (profile_scores >= thresholds)
    )
    if not eligible.any():
        return _empty_profile_anchors()

    eligible_rows = np.flatnonzero(eligible)
    best_scores = np.full(n_genes, -np.inf, dtype=np.float64)
    np.maximum.at(
        best_scores,
        candidate_genes[eligible_rows],
        profile_scores[eligible_rows],
    )
    winning_rows = eligible_rows[
        profile_scores[eligible_rows]
        == best_scores[candidate_genes[eligible_rows]]
    ]
    winning_genes, first = np.unique(
        candidate_genes[winning_rows], return_index=True
    )
    selected_profile = np.full(n_genes, -1, dtype=np.int32)
    selected_profile[winning_genes] = profile_ids[winning_rows[first]]

    queries = np.asarray(hit_queries, dtype=np.int32)
    targets = np.asarray(hit_targets, dtype=np.int32)
    scores = np.asarray(hit_scores, dtype=np.float64)
    outgoing = (
        (selected_profile[queries] >= 0)
        & (cluster_by_gene[targets] == selected_profile[queries])
        & (queries != targets)
        & (scores > 0.0)
    )
    reverse = (
        (selected_profile[targets] >= 0)
        & (cluster_by_gene[queries] == selected_profile[targets])
        & (queries != targets)
        & (scores > 0.0)
    )
    outgoing_keys = (
        queries[outgoing].astype(np.int64) * n_genes + targets[outgoing]
    )
    reverse_rows = np.flatnonzero(reverse)
    reverse_keys = (
        targets[reverse_rows].astype(np.int64) * n_genes
        + queries[reverse_rows]
    )
    if len(outgoing_keys) and len(reverse_keys):
        reverse_rows = reverse_rows[
            ~np.isin(reverse_keys, np.unique(outgoing_keys))
        ]

    anchor_genes = np.concatenate((queries[outgoing], targets[reverse_rows]))
    anchor_members = np.concatenate((targets[outgoing], queries[reverse_rows]))
    anchor_scores = np.concatenate((scores[outgoing], scores[reverse_rows]))
    if len(anchor_genes) == 0:
        return _empty_profile_anchors()
    best_anchor_scores = np.full(n_genes, -np.inf, dtype=np.float64)
    np.maximum.at(best_anchor_scores, anchor_genes, anchor_scores)
    tied_anchor_rows = np.flatnonzero(
        anchor_scores == best_anchor_scores[anchor_genes]
    )
    # Historical strict expansion iterated cluster members in file order and
    # retained the first member on equal sequence-hit scores. Preserve that
    # deterministic tie rule instead of depending on hit-array order.
    order = np.lexsort((
        member_rank[anchor_members[tied_anchor_rows]],
        anchor_genes[tied_anchor_rows],
    ))
    ordered_rows = tied_anchor_rows[order]
    selected_genes, first = np.unique(
        anchor_genes[ordered_rows], return_index=True
    )
    selected_rows = ordered_rows[first]
    return _ProfileAnchors(selected_genes, selected_profile[selected_genes],
                           anchor_members[selected_rows], anchor_scores[selected_rows],
                           best_scores[selected_genes])


def _trace_profile_anchors(anchors, gene_names, profiles, database, cpu):
    """Trace only selected anchors with a bounded queue and stable output order."""
    from .profile_spans import profile_alignment_span
    if isinstance(cpu, (bool, np.bool_)) or not isinstance(cpu, (int, np.integer)) or cpu < 1:
        raise ValueError("Profile alignment tracing requires a positive integer CPU budget")

    def trace(index):
        gene, cluster, member = (int(array[index]) for array in
                                 (anchors.genes, anchors.profiles, anchors.members))
        evidence = profile_alignment_span(profiles[cluster], database.get_sequence(gene),
                                          expected_score=anchors.profile_scores[index])
        return {"gene_id": gene, "gene_name": gene_names[gene], "profile_cluster_id": cluster,
                "anchor_gene_id": member, "anchor_name": gene_names[member],
                "anchor_score": float(anchors.anchor_scores[index]), **evidence.as_record()}

    count = len(anchors.genes)
    if count == 0:
        return []
    # Compile the selective Numba signature before worker threads enter it.
    rows = [None] * count
    rows[0] = trace(0)
    workers = min(int(cpu), count - 1)
    if workers <= 1:
        for index in range(1, count):
            rows[index] = trace(index)
        return rows
    indices = iter(range(1, count))
    with ThreadPoolExecutor(max_workers=workers) as executor:
        pending = {executor.submit(trace, index): index
                   for index in (next(indices) for _ in range(min(2 * workers, count - 1)))}
        while pending:
            completed, _ = wait(pending, return_when=FIRST_COMPLETED)
            for future in completed:
                index = pending.pop(future)
                rows[index] = future.result()
                next_index = next(indices, None)
                if next_index is not None:
                    pending[executor.submit(trace, next_index)] = next_index
    return rows


def build_strict_profile_edges(
    gene_names: Sequence[str],
    clusters: Sequence[Sequence[int]],
    profile_hits: ProfileHits,
    self_thresholds: Mapping[int, float],
    hit_queries,
    hit_targets,
    hit_scores,
    alignment_policy: str = "off",
    profiles: Mapping[int, MSAProfile] | None = None,
    sequence_database: SpeciesSequences | None = None,
    cpu: int = 1,
    alignment_trace: list | None = None,
) -> IndexedEdges:
    """Create the original anchors, optionally removing poorly aligned links."""
    from .profile_spans import validate_profile_alignment_policy
    validate_profile_alignment_policy(alignment_policy)
    if alignment_policy != "off" and (
        profiles is None or sequence_database is None or not isinstance(alignment_trace, list)
        or alignment_trace
    ):
        raise ValueError("Profile alignment guard requires profiles, sequences and an empty evidence list")
    anchors = _select_strict_profile_anchors(gene_names, clusters, profile_hits, self_thresholds,
                                            hit_queries, hit_targets, hit_scores)
    keep = slice(None)
    if alignment_policy != "off":
        evidence = _trace_profile_anchors(anchors, gene_names, profiles, sequence_database, cpu)
        alignment_trace.extend(evidence)
        keep = np.array([row["passes_guard"] for row in evidence], dtype=bool)
    return deduplicate_undirected_edges(gene_names, anchors.genes[keep],
                                       anchors.members[keep], anchors.anchor_scores[keep])


def expand_profiles(
    clusters: Sequence[Sequence[int]],
    gene_names: Sequence[str],
    fasta_directory: str,
    files: Sequence[str],
    matrix_name: str,
    cpu: int,
    evalue_threshold: float,
    hit_queries,
    hit_targets,
    hit_scores,
    calibrate_weakest_member: bool = False,
    gene_to_species=None,
    min_profile_species: int = 1,
    calibrate_single_copy_profiles: bool = False,
    sequence_weighting: str = "none",
    alignment_policy: str = "off",
    selective_mode: str = "off",
    selective_output_directory=None,
    selective_evidence: list | None = None,
    projection_policy: str = "legacy",
) -> ProfileExpansionResult:
    """Run the complete strict profile-expansion stage."""
    from .profile_spans import validate_profile_alignment_policy
    validate_profile_alignment_policy(alignment_policy)
    validate_profile_projection_combination(projection_policy, sequence_weighting, alignment_policy)
    if alignment_policy != "off" and sequence_weighting != "none":
        raise ValueError("Combined profile weighting and alignment guards require a separate experiment")
    if selective_mode not in ("off", "builtin_reselect", "hmmer_score_only", "hmmer_reselect"):
        raise ValueError("Unknown selective profile mode")
    if selective_mode != "off" and (
        alignment_policy != "off" or sequence_weighting != "none" or calibrate_weakest_member
        or calibrate_single_copy_profiles or min_profile_species != 1
        or matrix_name != "BLOSUM62" or evalue_threshold != 0.0001
        or selective_output_directory is None or not isinstance(selective_evidence, list) or selective_evidence
        or isinstance(cpu, (bool, np.bool_)) or not isinstance(cpu, (int, np.integer)) or not 1 <= cpu <= 16
        or os.environ.get("CUDA_VISIBLE_DEVICES") != ""
    ):
        raise ValueError("Selective pilot requires original BLOSUM62/unweighted/uncalibrated settings and fresh evidence")
    if selective_mode == "off" and (selective_output_directory is not None or selective_evidence is not None):
        raise ValueError("Selective evidence requires an active experimental mode")
    os.environ["OMP_NUM_THREADS"] = str(cpu)
    sequence_database = load_global_sequence_database(
        fasta_directory, files, gene_names
    )
    profiles = build_cluster_profiles(
        clusters,
        gene_names,
        sequence_database,
        matrix_name,
        cpu,
        gene_to_species=gene_to_species,
        min_species_count=min_profile_species,
        **({"sequence_weighting": sequence_weighting} if sequence_weighting != "none" else {}),
        **({"projection_policy": projection_policy} if projection_policy != "legacy" else {}),
    )
    construction_policies = (
        tuple({"cluster_id": int(cluster), "sequence_weighting": profile.sequence_weighting,
               "projection_policy": profile.projection_policy,
               "effective_sequence_count": float(profile.effective_sequence_count)}
              for cluster, profile in sorted(profiles.items()))
        if projection_policy != "legacy" and sequence_weighting != "none" else ()
    )
    if any(row["sequence_weighting"] != sequence_weighting or row["projection_policy"] != projection_policy
           or not np.isfinite(row["effective_sequence_count"]) or row["effective_sequence_count"] <= 0
           for row in construction_policies):
        raise ValueError("Joint profile construction did not preserve both requested policies and finite effective counts")
    profile_hits = search_genes_against_profiles(
        profiles,
        sequence_database,
        matrix_name,
        cpu,
        evalue_threshold=evalue_threshold,
    )
    calibration_profile_ids = None
    calibrate_profiles = calibrate_weakest_member
    if calibrate_single_copy_profiles and not calibrate_weakest_member:
        calibration_profile_ids = select_single_copy_profile_ids(
            profiles, clusters, gene_to_species
        )
        calibrate_profiles = True
    self_thresholds = compute_profile_self_thresholds(
        profiles,
        gene_names,
        sequence_database,
        cpu,
        matrix_name=matrix_name,
        calibrate_weakest_member=calibrate_profiles,
        calibration_profile_ids=calibration_profile_ids,
    )
    alignment_trace = []
    if selective_mode == "off":
        edges = build_strict_profile_edges(
            gene_names,
            clusters,
            profile_hits,
            self_thresholds,
            hit_queries,
            hit_targets,
            hit_scores,
            **({"alignment_policy": alignment_policy, "profiles": profiles,
                "sequence_database": sequence_database, "cpu": cpu, "alignment_trace": alignment_trace}
               if alignment_policy != "off" else {}),
        )
    else:
        from .selective_profiles import selective_profile_edges
        edges, evidence = selective_profile_edges(
            gene_names, clusters, profiles, profile_hits, self_thresholds,
            hit_queries, hit_targets, hit_scores, sequence_database,
            mode=selective_mode, output_directory=selective_output_directory, cpu=cpu,
        )
        selective_evidence.append(evidence)
    return ProfileExpansionResult(
        edges=edges,
        profiles_built=len(profiles),
        profile_candidates=profile_hits.candidate_count,
        significant_profile_hits=len(profile_hits.scores),
        calibrated_profiles=(
            len(profiles)
            if calibrate_weakest_member
            else len(calibration_profile_ids or ())
        ),
        profile_effective_counts=(
            tuple((int(cluster), float(profile.effective_sequence_count))
                  for cluster, profile in sorted(profiles.items()))
            if sequence_weighting != "none" else ()
        ),
        alignment_evidence=tuple(alignment_trace),
        alignment_profiles=tuple(
            (cluster, tuple(profiles[cluster].member_ids))
            for cluster in sorted({row["profile_cluster_id"] for row in alignment_trace})
        ),
        profile_construction_policies=construction_policies,
    )
