from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest import TestCase
import json

from marker_effect import contrast, reconcile
from marker_topology import compare, digest, phy, split, supports


class MarkerChecks(TestCase):
    def test_distinguish_pair_loss_from_confidence_change(self):
        left = SimpleNamespace(ortholog_pairs=(("a", "b"), ("a", "c")),
                               ortholog_pair_confidence=(("a", "b", "high"), ("a", "c", "medium")),
                               root_groups=(("a", "b", "c"),))
        right = SimpleNamespace(ortholog_pairs=(("a", "b"), ("b", "c")),
                                ortholog_pair_confidence=(("a", "b", "medium"), ("b", "c", "medium")),
                                root_groups=(("a",), ("b", "c")))
        result = contrast(left, right)
        for key in ("removed", "added", "confidence_changes", "changed_group_families"):
            self.assertEqual(result[key], 1)
        right.ortholog_pairs = ()
        with self.assertRaisesRegex(ValueError, "confidence"):
            contrast(left, right)

    def test_reconcile_retains_reference_under_identical_trees(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp)/"tree.nwk"
            path.write_text("[&R] ((a:1,b:1):1,c:2);")
            owners = dict(x="a", y="b", z="c")
            tree = phy.parse_species_tree(path, list(owners.values())).tree
            raw = "(g00000000:1,g00000001:1,g00000002:1);"
            x, x_hashes = reconcile(raw, tuple(owners), owners, tree, "F")
            y, y_hashes = reconcile(raw, tuple(owners), owners, tree, "F")
            self.assertEqual(x_hashes, y_hashes)
            self.assertEqual(contrast(x, y)["reference_pairs"], 3)
            self.assertEqual(contrast(x, y)["changed_pair_families"], 0)

    def test_split_orientation_and_missing_support(self):
        taxa = set("abcd")
        self.assertEqual(split(set("ab"), taxa), split(set("cd"), taxa))
        with TemporaryDirectory() as tmp:
            path = Path(tmp)/"tree.nwk"
            raw = "((s00000000,s00000001)0.99,s00000002,s00000003);"
            path.write_text(raw)
            clades = {frozenset("cd")}
            self.assertEqual(supports(path, clades, taxa), {frozenset("ab"): .99})
            with self.assertRaisesRegex(ValueError, "disagree"):
                supports(path, {frozenset("ac")}, taxa)
            path.write_text(raw.replace("0.99", ""))
            with self.assertRaisesRegex(ValueError, "support"):
                supports(path, clades, taxa)

    def test_rerooting_is_not_a_split_change(self):
        with TemporaryDirectory() as tmp:
            dirs = Path(tmp)/"ref", Path(tmp)/"trial"
            for folder, rooted in zip(dirs, ("((a,b),(c,d));", "(a,(b,(c,d)));")):
                stage = folder/"species_tree_inference"
                for name in ("alignments", "candidate_fastas"):
                    (stage/name).mkdir(parents=True)
                    (stage/name/"F.faa").write_text(">a\nAL\n>b\nMK\n>c\nLL\n>d\nTA\n")
                path = folder/"species_tree.rooted.nwk"
                path.write_text(rooted)
                (stage/"species_tree.raw.nwk").write_text(
                    "((s00000000,s00000001)0.8,s00000002,s00000003);")
                matrix = stage/"species_tree_alignment.faa"
                matrix.write_text(">s00000000\nAL\n>s00000001\nMK\n>s00000002\nLL\n>s00000003\nTA\n")
                record = dict(status="complete", selected_family_ids=["F"], placement_family_ids=[],
                              minimum_core_taxa=2, species_tree_sha256=digest(path),
                              supermatrix_sha256=digest(matrix))
                (stage/"checkpoint.json").write_text(json.dumps(record))
            result = compare(*dirs)
            self.assertEqual(result["rooted_lost"], 1)
            self.assertEqual(result["trial"]["shared"]["count"], 1)
            self.assertEqual(result["trial"]["unique"]["count"], 0)
            matrix.write_text(matrix.read_text().replace("AL", "ML"))
            with self.assertRaisesRegex(ValueError, "Unverified"):
                compare(*dirs)
            record["supermatrix_sha256"] = digest(matrix)
            (stage/"checkpoint.json").write_text(json.dumps(record))
            with self.assertRaisesRegex(ValueError, "residues"):
                compare(*dirs)
