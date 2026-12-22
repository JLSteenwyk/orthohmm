import json
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest

import numpy as np

from profile_cli import evidence, expansion_evidence, graph_evidence, inputs, prepared_inputs, summarize


class ProfileChecks(unittest.TestCase):
    def setUp(self):
        workspace = TemporaryDirectory()
        self.addCleanup(workspace.cleanup)
        self.root = Path(workspace.name)

    def test_digests_change_for_scores_and_order(self):
        hit = SimpleNamespace(target_indices=np.array([0, 1]), query_indices=np.zeros(2),
                              scores=np.array([3., 2.]), evalues=np.zeros(2))
        expected = evidence(hit)
        hit.scores[0] = np.nextafter(3., 4.)
        self.assertNotEqual(expected["scores"], evidence(hit)["scores"])
        hit.target_indices[:] = [1, 0]
        self.assertNotEqual(expected["target_indices"], evidence(hit)["target_indices"])

    def test_graph_fingerprints_order_weights_and_partitions(self):
        path = self.root / "clusters"
        path.write_text("a b\nc\n")
        edges = SimpleNamespace(gene_names=["a", "b", "c"], sources=np.array([0, 1]),
                                targets=np.array([1, 2]), weights=np.array([1., .1]))
        expected = graph_evidence(edges, path)
        for field in ("gene_names", "sources", "targets", "weights"):
            value = getattr(edges, field)
            setattr(edges, field, value[::-1])
            self.assertNotEqual(expected, graph_evidence(edges, path))
            setattr(edges, field, value)
        path.write_text("a\nb c\n")
        self.assertNotEqual(expected, graph_evidence(edges, path))

    def test_expansion_arrays_and_order(self):
        pairs = np.arange(8, dtype=np.int32).reshape(4, 2)
        scores = np.array([9, 9, 7, 2], dtype=np.int32)
        expected = expansion_evidence(pairs, scores)
        self.assertEqual(expected["count"], 4)
        self.assertNotEqual(expected, expansion_evidence(pairs, scores+1))
        self.assertNotEqual(expected, expansion_evidence(pairs[::-1].copy(), scores))
        with self.assertRaises(ValueError):
            expansion_evidence(pairs, scores[:-1])

    def test_require_complete_pair_set_and_actual_backend(self):
        rows = [dict(stage="_filter_significant_indexed", seconds=0.5, query=q, target=t,
                     count=1, kept=0, hits={}, candidates={}) for q in "AB" for t in "AB"]

        def report(records):
            (self.root / "1.jsonl").write_text("".join(json.dumps(r) + "\n" for r in records))
            return summarize(self.root, 2)

        with self.assertRaisesRegex(ValueError, "CPU scoring"):
            report(rows)
        rows.insert(0, dict(stage="batch_viterbi_c", seconds=1.0, cpu=2.0))
        with self.assertRaisesRegex(ValueError, "missing"):
            report(rows[:-1])
        with self.assertRaisesRegex(ValueError, "duplicate"):
            report(rows + rows[1:2])
        with self.assertRaisesRegex(ValueError, "missing"):
            report([rows[0], rows[2], rows[3]])
        subset = summarize(self.root, 2, expected_pairs=[("A", "B"), ("B", "A")])
        self.assertEqual(len(subset["comparisons"]), 2)
        with self.assertRaisesRegex(ValueError, "missing"):
            summarize(self.root, 2, expected_pairs=[("A", "A"), ("B", "B")])
        result = report(rows[::-1])
        self.assertEqual(result["comparisons"][0]["query"], "A")
        self.assertEqual(result["summed_worker_times"]["batch_viterbi_c"]["cpu"], 2.)
        rows[0]["scored_pairs"] = 4
        rows.append(dict(stage="expansion.batch_viterbi_multipair_c", seconds=1,
                         scored_pairs=2, max_width=32))
        with self.assertRaisesRegex(ValueError, "scoring count"):
            report(rows)
        rows.append(dict(stage="expansion._score_profile_pairs", seconds=1,
                         expansion=dict(count=2)))
        stats = report(rows)["summed_worker_times"]
        self.assertEqual(stats["expansion.batch_viterbi_multipair_c"]["max_width"], 32)
        with self.assertRaisesRegex(ValueError, "Inconsistent native widths"):
            report(rows + [dict(rows[-2], max_width=8)])
        rows[0]["scored_pairs"] = 1
        with self.assertRaisesRegex(ValueError, "scoring count"):
            report(rows)

    def test_simulation_sizes_follow_observed_taxon_count(self):
        for n in range(1, 9):
            (self.root / f"{n}.fasta").write_bytes(b">gene\nAXL\n")
            if n in (5, 6, 8):
                self.assertEqual(len(prepared_inputs(self.root, n)[1]), n)
            with self.assertRaisesRegex(ValueError, "number"):
                prepared_inputs(self.root, n+1)

    def test_changed_inputs_rejected(self):
        source = self.root / "benchmarks/results/orthohmm_generations_20261022_v2/input"
        source.mkdir(parents=True)
        plan = self.root / "manuscript/hmm_frontier_20261020/assets_speed/plan.json"
        plan.parent.mkdir(parents=True)
        files = []
        for i in range(3):
            path = source / f"{i}.faa"
            path.write_text("changed")
            files.append(dict(path=str(path), sha256="0"*64))
        plan.write_text(json.dumps({"input": files}))
        with self.assertRaisesRegex(ValueError, "unexpected input"):
            inputs(self.root, 3)


if __name__ == "__main__":
    unittest.main()
