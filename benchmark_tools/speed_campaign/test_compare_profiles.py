import json
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory
import unittest

from compare_profiles import compare
from profile_cli import digest, summarize


class TestParity(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.left = Path(temp.name) / "left"
        self.right = Path(temp.name) / "right"
        self.phy = Path("out/orthohmm_phylogeny")
        self.work = Path("out/orthohmm_working_res")
        files = [Path("input/a"), Path("out/orthohmm_orthogroups.txt")]
        files += [self.work / f for f in (
            "orthohmm_edges.txt", "orthohmm_edges_clustered.txt", "phylogeny_candidate_merges.json",
            "phylogeny_candidate_seeds.tsv", "phylogeny_candidate_superfamilies.txt")]
        files += [self.work / "high_sensitivity_checkpoint" / f for f in (
            "gene_names.txt", "gene_to_species.npy", "hit_queries.npy", "hit_targets.npy", "hit_scores.npy")]
        files += [self.phy / f for f in (
            "species_tree.rooted.nwk", "orthohmm_hierarchical_orthogroups.tsv",
            "orthohmm_pairwise_orthologs.tsv", "orthohmm_pairwise_orthologs_confidence.tsv",
            "orthohmm_reconciliation_nodes.tsv", "orthohmm_root_hogs.tsv")]
        files += [self.phy / "gene_trees" / f"Family1.{kind}.nwk"
                  for kind in ("raw", "rooted", "reconciled")]
        for name in files:
            path = self.left / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(b"data")
        (self.left / "manifest.json").write_text(json.dumps({
            "flags": ["--phylogeny", "reconcile"], "inputs": {"a": digest(self.left / "input/a")}}))
        (self.left / "metrics.json").write_text(json.dumps({
            "status": "complete", "counts": {"search_candidates": 1, "significant_hits": 1,
                                              "phylogeny_reconciled_families": 1}}))
        self.write_trace(self.left, "score1")
        shutil.copytree(self.left, self.right)

    @staticmethod
    def write_trace(folder, score, expansion_score="expansion1"):
        rows = [dict(stage="batch_viterbi_c", seconds=1.0),
                dict(stage="_filter_significant_indexed", seconds=0.2, query="a", target="a",
                     count=1, kept=1, hits={"scores": score}, candidates={"scores": score})]
        if expansion_score:
            rows.append(dict(stage="expansion._score_profile_pairs", seconds=0.5,
                             expansion=dict(count=1, pairs="pairs", scores=expansion_score)))
        trace = folder / "trace"
        trace.mkdir(exist_ok=True)
        (trace / "1.jsonl").write_text("".join(json.dumps(r) + "\n" for r in rows))
        (folder / "profile.json").write_text(json.dumps(summarize(trace, 1)))

    def test_complete(self):
        self.assertEqual(compare(self.left, self.right)["identical_files"], 20)

    def test_score_drift(self):
        self.write_trace(self.right, "score2")
        with self.assertRaisesRegex(ValueError, "hit arrays"):
            compare(self.left, self.right)

    def test_graph_drift(self):
        (self.right / self.work / "orthohmm_edges.txt").write_bytes(b"changed")
        with self.assertRaisesRegex(ValueError, "output differences"):
            compare(self.left, self.right)

    def test_expansion_drift(self):
        self.write_trace(self.right, "score1", "expansion2")
        with self.assertRaisesRegex(ValueError, "expansion pairs"):
            compare(self.left, self.right, allow_legacy=True)

    def test_partial_comparison_requires_explicit_opt_in(self):
        self.write_trace(self.left, "score1", None)
        with self.assertRaisesRegex(ValueError, "missing expansion"):
            compare(self.left, self.right)
        self.assertFalse(compare(self.left, self.right, allow_legacy=True)["expansion_checked"])

    def test_species_tree_does_not_mask_missing_rooted_gene_tree(self):
        (self.right / self.phy / "gene_trees/Family1.rooted.nwk").unlink()
        with self.assertRaisesRegex(ValueError, "missing rooted"):
            compare(self.left, self.right)
