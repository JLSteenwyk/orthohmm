import pickle
import subprocess
import sys

import numpy as np
import pytest

from orthohmm.search import msa_profile, profile_expansion

from orthohmm.search.profile_expansion import (
    ProfileHits,
    build_cluster_profiles,
    build_strict_profile_edges,
    compute_profile_self_thresholds,
    load_global_sequence_database,
    select_single_copy_profile_ids,
)


def _edge_map(edges):
    return {
        (int(source), int(target)): float(weight)
        for source, target, weight in zip(
            edges.sources, edges.targets, edges.weights
        )
    }


@pytest.mark.parametrize("dtype", [np.uint8, np.int32])
def test_profile_decoding_preserves_unknowns_and_order(dtype):
    sequence = np.arange(256, dtype=dtype)
    expected = "ACDEFGHIKLMNPQRSTVWY" + "X" * 236
    for step in (1, -1, 3):
        assert profile_expansion._decode_sequence(sequence[::step]) == expected[::step]
    assert profile_expansion._decode_sequence(sequence[:0]) == ""


def test_profile_worker_preserves_expected_no_profile_result(monkeypatch):
    monkeypatch.setattr(msa_profile, "build_msa_profile", lambda *args: None)
    assert profile_expansion._build_profile_worker((7, [], [], None, None)) == (7, None)


@pytest.mark.parametrize("entry", ["_build_profile_worker", "_build_profile_batch"])
def test_spawned_profile_entry_point_does_not_import_scoring_engine(entry):
    # Simulate the console script loading the CLI and spawn resolving its task.
    script = """
import pickle
import sys
before = set(sys.modules)
from orthohmm.orthohmm import main
worker = pickle.loads(sys.stdin.buffer.read())
assert callable(worker)
unexpected = (set(sys.modules) - before) & {"numba", "orthohmm.search.viterbi"}
assert not unexpected, unexpected
"""
    subprocess.run(
        [sys.executable, "-c", script],
        input=pickle.dumps(getattr(profile_expansion, entry)),
        check=True,
        timeout=60,
    )


def test_missing_native_library_stops_serial_profile_build(monkeypatch):
    error = OSError("pair_align.so: cannot open shared object file")

    def fail(*args):
        raise error

    monkeypatch.setattr(msa_profile, "build_msa_profile", fail)
    with pytest.raises(RuntimeError, match="cluster 7.*pair_align.so") as caught:
        profile_expansion._execute_profile_build_tasks([(7, [], [], None, None)], 1, 1)
    assert caught.value.__cause__ is error


@pytest.mark.parametrize("cpu", [1, 2])
def test_unexpected_profile_error_propagates_from_serial_and_spawn_workers(cpu):
    # Invalid encoded data exercises a real worker failure without changing a library.
    tasks = [(7, ["a"], [np.array([-100], dtype=np.int16)], None, None),
             (8, [], [], None, None)]
    with pytest.raises(RuntimeError, match="Profile construction failed for cluster 7"):
        profile_expansion._execute_profile_build_tasks(tasks, 2, cpu)


def test_profile_batches_preserve_order_and_bound_residues():
    sizes = [1, 1, 1, 16383, 16385, 10240, 8192, 1]
    tasks = ((i, [], [range(n)]) for i, n in enumerate(sizes))
    batches = profile_expansion._profile_batches(tasks, 2)
    assert [[t[0] for t in batch] for batch in batches] == [[0, 1], [2, 3], [4], [5], [6, 7]]
    assert list(profile_expansion._profile_batches(iter(()), 8)) == []


def test_spawned_batches_match_serial_profiles(tmp_path):
    records = [(f"g{i}_{j}", "XXXX" if i == 12 else seq)
               for i in range(65) for j, seq in enumerate(("ACDE", "ACE", "ADE"))]
    (tmp_path / "a.fa").write_text("".join(f">{name}\n{seq}\n" for name, seq in records))
    names = [name for name, _ in records]
    db = load_global_sequence_database(str(tmp_path), ["a.fa"], names)
    clusters = [list(range(i, i+3)) for i in range(0, len(names), 3)]
    args = (clusters, names, db, "BLOSUM62")
    serial = build_cluster_profiles(*args, cpu=1)
    parallel = build_cluster_profiles(*args, cpu=2)
    assert serial.keys() == parallel.keys() == set(range(65)) - {12}
    for key, profile in serial.items():
        for name, value in vars(profile).items():
            np.testing.assert_equal(value, getattr(parallel[key], name))


def test_load_global_sequence_database_preserves_gene_table_order(tmp_path):
    (tmp_path / "a.fa").write_text(">a1\nACDE\n>a2\nFGHI\n")
    (tmp_path / "b.fa").write_text(">b1\nKLMN\n")

    database = load_global_sequence_database(
        str(tmp_path), ["a.fa", "b.fa"], ["b1", "a2", "a1"]
    )

    assert database.ids == ["b1", "a2", "a1"]
    assert database.lengths.tolist() == [4, 4, 4]


def test_build_cluster_profiles_skips_clusters_outside_size_range(tmp_path):
    (tmp_path / "a.fa").write_text(
        ">a1\nACDEFG\n>a2\nACDEYG\n>a3\nACDEWG\n>a4\nTTTTTT\n"
    )
    names = ["a1", "a2", "a3", "a4"]
    database = load_global_sequence_database(
        str(tmp_path), ["a.fa"], names
    )

    profiles = build_cluster_profiles(
        [[0, 1, 2], [3]],
        names,
        database,
        "BLOSUM62",
        cpu=1,
    )

    assert list(profiles) == [0]
    assert profiles[0].member_ids == ["a1", "a2", "a3"]


def test_build_cluster_profiles_requires_cross_species_support(tmp_path):
    (tmp_path / "a.fa").write_text(
        ">a1\nACDEFG\n>a2\nACDEYG\n>a3\nACDEWG\n"
        ">b1\nKLMNPQ\n>b2\nKLMNAQ\n>b3\nKLMNWQ\n"
    )
    names = ["a1", "a2", "a3", "b1", "b2", "b3"]
    database = load_global_sequence_database(
        str(tmp_path), ["a.fa"], names
    )

    profiles = build_cluster_profiles(
        [[0, 1, 2], [3, 4, 5]],
        names,
        database,
        "BLOSUM62",
        cpu=1,
        gene_to_species=[0, 0, 0, 0, 1, 2],
        min_species_count=3,
    )

    assert list(profiles) == [1]


def test_profile_species_gate_requires_species_mapping(tmp_path):
    (tmp_path / "a.fa").write_text(
        ">a1\nACDEFG\n>a2\nACDEYG\n>a3\nACDEWG\n"
    )
    names = ["a1", "a2", "a3"]
    database = load_global_sequence_database(
        str(tmp_path), ["a.fa"], names
    )

    with np.testing.assert_raises_regex(
        ValueError, "gene_to_species is required"
    ):
        build_cluster_profiles(
            [[0, 1, 2]],
            names,
            database,
            "BLOSUM62",
            cpu=1,
            min_species_count=3,
        )


def test_parallel_profile_build_matches_serial(tmp_path):
    (tmp_path / "a.fa").write_text(
        ">a1\nACDEFG\n>a2\nACDEYG\n>a3\nACDEWG\n"
        ">b1\nKLMNPQ\n>b2\nKLMNAQ\n>b3\nKLMNWQ\n"
    )
    names = ["a1", "a2", "a3", "b1", "b2", "b3"]
    database = load_global_sequence_database(
        str(tmp_path), ["a.fa"], names
    )
    clusters = [[0, 1, 2], [3, 4, 5]]

    serial = build_cluster_profiles(
        clusters, names, database, "BLOSUM62", cpu=1
    )
    parallel = build_cluster_profiles(
        clusters, names, database, "BLOSUM62", cpu=2
    )

    assert sorted(parallel) == sorted(serial)
    for cluster_id in serial:
        assert parallel[cluster_id].member_ids == serial[cluster_id].member_ids
        np.testing.assert_array_equal(
            parallel[cluster_id].match_emissions,
            serial[cluster_id].match_emissions,
        )


def test_weakest_member_jackknife_never_tightens_threshold(tmp_path):
    (tmp_path / "a.fa").write_text(
        ">a1\nACDEFGHIKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWY\n"
        ">a2\nACDEFGHIKLMNPQRSTVWYACDEYGHIKLMNPQRSTVWY\n"
        ">a3\nACDEYGHIKLMAPQRSTVWYFCDEFGHIKLMNPQKSTVWY\n"
    )
    names = ["a1", "a2", "a3"]
    database = load_global_sequence_database(
        str(tmp_path), ["a.fa"], names
    )
    profiles = build_cluster_profiles(
        [[0, 1, 2]], names, database, "BLOSUM62", cpu=1
    )

    in_sample = compute_profile_self_thresholds(
        profiles, names, database, cpu=1
    )
    calibrated = compute_profile_self_thresholds(
        profiles,
        names,
        database,
        cpu=1,
        matrix_name="BLOSUM62",
        calibrate_weakest_member=True,
    )

    assert calibrated[0] < in_sample[0]


def test_jackknife_can_be_limited_to_single_copy_profiles(tmp_path):
    (tmp_path / "a.fa").write_text(
        ">a1\nACDEFGHIKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWY\n"
        ">a2\nACDEFGHIKLMNPQRSTVWYACDEYGHIKLMNPQRSTVWY\n"
        ">a3\nACDEYGHIKLMAPQRSTVWYFCDEFGHIKLMNPQKSTVWY\n"
        ">b1\nKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWYACDEFGHI\n"
        ">b2\nKLMNPQRSTVWYACDEYGHIKLMNPQRSTVWYACDEFGHI\n"
        ">b3\nKLMAPQRSTVWYFCDEFGHIKLMNPQKSTVWYACDEFGHI\n"
    )
    names = ["a1", "a2", "a3", "b1", "b2", "b3"]
    clusters = [[0, 1, 2], [3, 4, 5]]
    database = load_global_sequence_database(str(tmp_path), ["a.fa"], names)
    profiles = build_cluster_profiles(
        clusters, names, database, "BLOSUM62", cpu=1
    )
    selected = select_single_copy_profile_ids(
        profiles, clusters, [0, 1, 2, 0, 0, 1]
    )
    strict = compute_profile_self_thresholds(
        profiles, names, database, cpu=1
    )
    calibrated = compute_profile_self_thresholds(
        profiles,
        names,
        database,
        cpu=1,
        matrix_name="BLOSUM62",
        calibrate_weakest_member=True,
        calibration_profile_ids=selected,
    )

    assert selected == {0}
    assert calibrated[0] < strict[0]
    assert calibrated[1] == strict[1]


def test_strict_profile_edges_use_best_profile_and_one_sequence_anchor():
    names = ["a", "b", "c", "d", "candidate"]
    clusters = [[0, 1], [2, 3], [4]]
    profile_hits = ProfileHits(
        profile_cluster_ids=np.array([0, 1], dtype=np.int32),
        gene_ids=np.array([4, 4], dtype=np.int32),
        scores=np.array([10.0, 9.0]),
        evalues=np.array([1e-20, 1e-20]),
        candidate_count=2,
    )
    # candidate->a exists, so its lower score is preferred over a->candidate.
    # candidate has no outgoing hit to b, so b->candidate is the fallback and
    # becomes the strongest anchor into selected profile 0.
    hit_queries = np.array([4, 0, 1, 4], dtype=np.int32)
    hit_targets = np.array([0, 4, 4, 2], dtype=np.int32)
    hit_scores = np.array([3.0, 7.0, 5.0, 8.0])

    edges = build_strict_profile_edges(
        names,
        clusters,
        profile_hits,
        {0: 8.0, 1: 8.0},
        hit_queries,
        hit_targets,
        hit_scores,
    )

    assert _edge_map(edges) == {(1, 4): 5.0}


def test_strict_profile_edges_reject_hits_below_weakest_member():
    names = ["a", "b", "candidate"]
    hits = ProfileHits(
        profile_cluster_ids=np.array([0], dtype=np.int32),
        gene_ids=np.array([2], dtype=np.int32),
        scores=np.array([7.9]),
        evalues=np.array([1e-20]),
        candidate_count=1,
    )

    edges = build_strict_profile_edges(
        names,
        [[0, 1], [2]],
        hits,
        {0: 8.0},
        np.array([2], dtype=np.int32),
        np.array([0], dtype=np.int32),
        np.array([5.0]),
    )

    assert len(edges) == 0
