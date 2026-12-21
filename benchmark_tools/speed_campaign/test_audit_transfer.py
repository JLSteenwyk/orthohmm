import json
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

from audit_transfer import compare_settings, digest, markers


class TransferChecks(TestCase):
    def test_placement_within_selected_markers(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            directory = root/"species_tree_inference"
            for folder in ("candidate_fastas", "alignments"):
                dest = directory/folder
                dest.mkdir(parents=True)
                for name in ("core", "placement"):
                    (dest/(name+".faa")).write_text(">a\nAL\n>b\nML\n")
            matrix = directory/"species_tree_alignment.faa"
            matrix.write_text(">a\nALAL\n>b\nMLML\n")
            tree = root/"species_tree.rooted.nwk"
            tree.write_text("(a:1,b:1);")
            selected = dict(selected_family_ids=["core", "placement"], minimum_core_taxa=3,
                            placement_family_ids=["placement"])
            record = dict(status="complete", **selected, species_tree_sha256=digest(tree),
                          supermatrix_sha256=digest(matrix))
            checkpoint = directory/"checkpoint.json"
            checkpoint.write_text(json.dumps(record))
            config = dict(families=2, placement_families=1, **selected)
            provenance = dict(results=dict(species_tree_families=2),
                              species_tree_inference=config, species_tree_sha256=digest(tree))
            self.assertIn(frozenset(("a", "b")), markers(root, provenance, {"a", "b"}))
            with self.assertRaisesRegex(ValueError, "Wrong species"):
                markers(root, provenance, {"a", "c"})
            for altered, reason in ((["missing"], "inventory"), (["core"], "checkpoint")):
                bad = dict(provenance, species_tree_inference=dict(config, placement_family_ids=altered))
                with self.assertRaisesRegex(ValueError, reason):
                    markers(root, bad, {"a", "b"})
            matrix.write_text(">a\nALLL\n>b\nMLML\n")
            with self.assertRaisesRegex(ValueError, "supermatrix"):
                markers(root, provenance, {"a", "b"})

    def test_changed_pair_rule_or_marker_identity_fails(self):
        data = dict(results=dict(candidate_families=7, reconciled_families=5, species_tree_families=2,
                                 checkpoint_hits=0, species_tree_checkpoint_hit=False),
                    input_proteomes=["a"], input_cluster_sha256="hash", mode="reconcile",
                    species_tree_mode="infer", species_tree_rooting="min_variance",
                    root_duplication_rule="species_overlap", pair_orthology_rule="positive_paralogy",
                    tools={}, membership_reconciliation=dict(policy="high_confidence_pair", constraints=1),
                    species_tree_inference=dict(selected_family_ids=["F", "G"],
                                                placement_family_ids=["F"], minimum_core_taxa=4))
        compare_settings(data, data.copy())
        with self.assertRaisesRegex(ValueError, "pair_orthology_rule"):
            compare_settings(data, dict(data, pair_orthology_rule="other"))
        changed = dict(data["species_tree_inference"], placement_family_ids=["G"])
        with self.assertRaisesRegex(ValueError, "assignment"):
            compare_settings(data, dict(data, species_tree_inference=changed))
