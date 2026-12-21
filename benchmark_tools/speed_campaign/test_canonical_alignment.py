from copy import deepcopy
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from canonical_alignment import UPSTREAM, alignment_hash, check_trial, differences, matched_search
from profile_cli import digest


class CanonicalAlignmentTest(unittest.TestCase):
    def test_alignment_ignores_serialization_but_not_gaps(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp)/"family.faa"
            path.write_text(">a\nA-B\n>b\nCDE\n")
            expected = alignment_hash(path)
            path.write_text(">b\ncd\ne\n>a\na-b\n")
            self.assertEqual(alignment_hash(path), expected)
            path.write_text(">a\nAB-\n>b\nCDE\n")
            self.assertNotEqual(alignment_hash(path), expected)

    def test_require_raw_search_and_all_upstream_files(self):
        names = ["high_sensitivity_checkpoint/"+p for p in
                 ("hit_queries.npy", "hit_targets.npy", "hit_scores.npy",
                  "gene_names.txt", "gene_to_species.npy")]
        data = dict(inputs={"a":"hash"}, pairs=[1], raw_scores=[2], expansion=[3],
                    files={"orthohmm_working_res/"+p:"hash" for p in names+list(UPSTREAM)})
        matched_search(data, deepcopy(data))
        for key in ("inputs","pairs","raw_scores","expansion"):
            with self.subTest(key=key), self.assertRaises(ValueError):
                matched_search(data, dict(data, **{key: []}))
        for key in data["files"]:
            other = deepcopy(data)
            other["files"][key] = "different"
            with self.subTest(key=key), self.assertRaises(ValueError):
                matched_search(data, other)

    def test_family_inventory_checks_both_roles(self):
        gene = "candidate_fastas/F.faa"
        marker = "species_tree_inference/"+gene
        ref = {gene:("a","b"), marker:("c","d")}
        self.assertEqual(differences(ref, {**ref, marker:("c","e")}), {"genes":0,"markers":1})
        for bad in ({gene:("a","b")}, {**ref, marker:("e","d")}, {**ref, gene:("c","d")}):
            with self.assertRaises(ValueError):
                differences(ref, bad)

    def test_control_rejects_arrival_order_and_unreported_overrides(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root/"out").mkdir()
            tools = {}
            for name in ("FastTree", "mafft"):
                path = root/name
                path.write_text(name)
                tools[str(path)] = digest(path)
            trial = dict(name="exact", tools=tools,
                         screen=digest(Path(__file__).with_name("alignment_screen.py")))
            flags = ["--search_result_order", "canonical", "--phylogeny", "reconcile",
                     "--species_tree_mode", "infer", "--aligner", "mafft",
                     "--tree_builder", "FastTree", "--phylogeny_candidates", "satellite_v2"]
            meta = dict(trial=trial, flags=flags)
            self.assertEqual(check_trial(root, meta, "exact"), 0)
            with self.assertRaisesRegex(ValueError, "Mislabeled"):
                check_trial(root, meta, "kalign")
            with self.assertRaisesRegex(ValueError, "Unexpected options"):
                check_trial(root, dict(meta, flags=flags[2:]), "exact")
            (root/"out/commands.jsonl").touch()
            with self.assertRaisesRegex(ValueError, "override"):
                check_trial(root, meta, "exact")
