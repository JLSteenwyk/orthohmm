"""Unit tests for orthohmm/externals.py (clustering + run-completion helpers)."""
import os

import numpy as np
import pytest

from orthohmm import externals
from orthohmm.externals import (
    check_if_mcl_command_completed,
    check_if_phmmer_command_completed,
    execute_leiden,
)
from orthohmm.helpers import IndexedEdges


# ─── completion-check helpers ───────────────────────────────────────────


class TestCheckPhmmerCompleted:
    def test_nonexistent_file_returns_false(self, tmp_path):
        assert check_if_phmmer_command_completed(str(tmp_path / "nope")) is False

    def test_incomplete_file_returns_false(self, tmp_path):
        p = tmp_path / "partial.txt"
        p.write_text("# header\nsome data\n")
        assert check_if_phmmer_command_completed(str(p)) is False

    def test_well_formed_phmmer_output_returns_true(self, tmp_path):
        # The completion sentinel phmmer writes is "# [ok]" on the last line.
        p = tmp_path / "done.txt"
        p.write_text("# header\nrow1\nrow2\n# [ok]\n")
        assert check_if_phmmer_command_completed(str(p)) is True


class TestCheckMclCompleted:
    def test_nonexistent_file_returns_false(self, tmp_path):
        assert check_if_mcl_command_completed(str(tmp_path / "nope")) is False

    def test_complete_mcl_output_returns_true(self, tmp_path):
        # MCL signals completion with its citation line on the last line.
        p = tmp_path / "done.txt"
        p.write_text(
            "cluster1 g1 g2\n"
            "cluster2 g3 g4\n"
            "    ( http://link.aip.org/link/?SJMAEL/30/121/1 )\n"
        )
        assert check_if_mcl_command_completed(str(p)) is True


# ─── execute_leiden (in-process Leiden CPM) ─────────────────────────────


def _write_edges_abc(directory, edges):
    """Helper: write an orthohmm_edges.txt under the expected working_res path."""
    wd = os.path.join(directory, "orthohmm_working_res")
    os.makedirs(wd, exist_ok=True)
    with open(os.path.join(wd, "orthohmm_edges.txt"), "w") as f:
        for a, b, w in edges:
            f.write(f"{a}\t{b}\t{w}\n")
    return wd


class TestExecuteLeiden:
    def test_two_disjoint_components_become_two_clusters(self, tmp_path):
        edges = [
            ("a1", "a2", 1.0),
            ("a2", "a3", 1.0),
            # disjoint from above:
            ("b1", "b2", 1.0),
            ("b2", "b3", 1.0),
        ]
        wd = _write_edges_abc(str(tmp_path), edges)
        execute_leiden(0.1, str(tmp_path))
        out = os.path.join(wd, "orthohmm_edges_clustered.txt")
        assert os.path.exists(out)
        clusters = [set(line.split()) for line in open(out) if line.strip()]
        # Should produce exactly two clusters; member sets correspond to the
        # two disjoint components
        assert {frozenset(c) for c in clusters} == {
            frozenset(["a1", "a2", "a3"]),
            frozenset(["b1", "b2", "b3"]),
        }

    def test_auto_resolution_picks_4x_min_weight(self, tmp_path, capsys):
        """Auto formula is γ = 4 × min(positive_weight)."""
        edges = [
            ("a", "b", 0.5),
            ("b", "c", 1.0),
            ("a", "c", 0.25),  # min = 0.25 → γ_auto = 1.0
        ]
        _write_edges_abc(str(tmp_path), edges)
        execute_leiden("auto", str(tmp_path))
        log = capsys.readouterr().out
        # γ printed as "γ=<value>" using 6-significant-digit %g formatting
        assert "γ=1" in log
        out = os.path.join(tmp_path, "orthohmm_working_res",
                           "orthohmm_edges_clustered.txt")
        assert os.path.exists(out)

    def test_output_format_matches_mcl_one_cluster_per_line(self, tmp_path):
        edges = [("g1", "g2", 1.0)]
        _write_edges_abc(str(tmp_path), edges)
        execute_leiden(0.1, str(tmp_path))
        content = open(
            os.path.join(tmp_path, "orthohmm_working_res",
                         "orthohmm_edges_clustered.txt")
        ).read()
        # One cluster on a single whitespace-separated line, no leading tag,
        # alphabetically sorted (matches what helpers.generate_orthogroup_
        # clusters_file consumes via .split())
        assert content.strip() == "g1 g2"

    def test_compact_edges_bypass_abc_reload(self, tmp_path):
        wd = os.path.join(tmp_path, "orthohmm_working_res")
        os.makedirs(wd)
        edges = IndexedEdges(
            gene_names=["a", "b", "c", "d"],
            sources=np.array([0, 2], dtype=np.int32),
            targets=np.array([1, 3], dtype=np.int32),
            weights=np.array([1.0, 1.0]),
        )
        execute_leiden(0.1, str(tmp_path), edges=edges)
        clusters = [
            line.split()
            for line in open(os.path.join(wd, "orthohmm_edges_clustered.txt"))
            if line.strip()
        ]
        assert clusters == [["a", "b"], ["c", "d"]]

    def test_compact_edges_can_include_isolated_genes(self, tmp_path):
        wd = os.path.join(tmp_path, "orthohmm_working_res")
        os.makedirs(wd)
        edges = IndexedEdges(
            gene_names=["a", "b", "isolated"],
            sources=np.array([0], dtype=np.int32),
            targets=np.array([1], dtype=np.int32),
            weights=np.array([1.0]),
        )

        execute_leiden(
            0.1,
            str(tmp_path),
            edges=edges,
            include_isolates=True,
        )

        clusters = [
            line.split()
            for line in open(os.path.join(wd, "orthohmm_edges_clustered.txt"))
            if line.strip()
        ]
        assert clusters == [["a", "b"], ["isolated"]]

    @pytest.mark.parametrize("isolates", [True, False])
    def test_sparse_ids_and_weak_edges(self, tmp_path, isolates):
        wd = tmp_path / "orthohmm_working_res"
        wd.mkdir()
        edges = IndexedEdges(
            gene_names=["a", "b", "unused", "c", "d"],
            sources=np.array([0, 1, 3], dtype=np.int32),
            targets=np.array([1, 3, 4], dtype=np.int32),
            weights=np.array([1., .001, 1.]),
        )
        execute_leiden(.1, str(tmp_path), edges=edges, include_isolates=isolates, seed=4)
        expected = ["a b", "c d"] + (["unused"] if isolates else [])
        assert (wd / "orthohmm_edges_clustered.txt").read_text().splitlines() == expected

    @pytest.mark.parametrize("a,b", [(-1, 1), (0, 2)])
    def test_direct_ids_must_address_the_gene_table(self, tmp_path, a, b):
        edges = IndexedEdges(["x", "y"], np.array([a]), np.array([b]), np.ones(1))
        with pytest.raises(ValueError, match="outside gene table"):
            execute_leiden(.1, str(tmp_path), edges=edges, include_isolates=True)

    @pytest.mark.parametrize("isolates", [True, False])
    @pytest.mark.parametrize("dtype", [np.int32, np.int64, ">i4"])
    def test_preserve_pair_order_weights_and_seed(self, tmp_path, monkeypatch, isolates, dtype):
        import leidenalg

        (tmp_path / "orthohmm_working_res").mkdir()
        # Non-contiguous columns, repeated edges, a loop and an unused vertex.
        pairs = np.array([(2, 3), (0, 3), (3, 3), (2, 3)], dtype=dtype)
        weights = np.array([.25, 0., .125, .5])[::-1]
        edges = IndexedEdges(list("abcd"), pairs[:, 0], pairs[:, 1], weights)
        partition = leidenalg.find_partition
        captured = []

        def check(graph, method, **kwargs):
            captured.append((graph.vcount(), graph.get_edgelist(), list(kwargs["weights"]),
                             kwargs["resolution_parameter"], kwargs["seed"]))
            return partition(graph, method, **kwargs)

        monkeypatch.setattr(leidenalg, "find_partition", check)
        execute_leiden("auto", str(tmp_path), edges=edges, include_isolates=isolates, seed=4)
        upper = 3 if isolates else 2
        expected = [(upper-1, upper), (0, upper), (upper, upper), (upper-1, upper)]
        assert captured == [(upper+1, expected, weights.tolist(), .5, 4)]

    @pytest.mark.parametrize("bad_column", ["sources", "targets", "weights"])
    def test_mismatched_edges_are_not_truncated(self, tmp_path, bad_column):
        edges = IndexedEdges(["a", "b"], np.array([0]), np.array([1]), np.ones(1))
        setattr(edges, bad_column, np.empty(0))
        with pytest.raises(ValueError, match="per edge"):
            execute_leiden(.1, str(tmp_path), edges=edges, include_isolates=True)

    def test_large_compact_edges_use_isolated_worker(self, tmp_path, monkeypatch):
        wd = os.path.join(tmp_path, "orthohmm_working_res")
        os.makedirs(wd)
        edges = IndexedEdges(
            gene_names=["a", "b", "isolated"],
            sources=np.array([0], dtype=np.int32),
            targets=np.array([1], dtype=np.int32),
            weights=np.array([1.0]),
        )
        monkeypatch.setattr(externals, "LEIDEN_ISOLATION_MIN_EDGES", 1)

        execute_leiden(
            0.1,
            str(tmp_path),
            edges=edges,
            include_isolates=True,
            seed=4,
        )

        clusters = [
            line.split()
            for line in open(os.path.join(wd, "orthohmm_edges_clustered.txt"))
            if line.strip()
        ]
        assert clusters == [["a", "b"], ["isolated"]]
        assert not any(
            name.startswith(".leiden-payload-") for name in os.listdir(wd)
        )
