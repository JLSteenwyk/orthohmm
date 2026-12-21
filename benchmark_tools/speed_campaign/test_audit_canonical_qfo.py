from copy import deepcopy
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

from audit_canonical_qfo import HITS, differences, digest, group_check, hit_files, reconstruct


class CanonicalReadback(TestCase):
    def test_marker_order_and_missing_taxa(self):
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            for category in ("candidate_fastas", "alignments"):
                d = folder/category
                d.mkdir()
                (d/"F.faa").write_text(">g00000000\nMA\n>g00000001\nAA\n")
                (d/"G.faa").write_text(">g00000001\nY\n>g00000000\nW\n")
            candidates = {"F":("b","a"), "G":("a","c")}
            owners = dict(a="Z", b="B", c="C")
            matrix = folder/"species_tree_alignment.faa"
            matrix.write_text(">s00000000\nAA-\n>s00000001\n--Y\n>s00000002\nMAW\n")
            reconstruct(folder, ["F", "G"], candidates, owners)
            with self.assertRaisesRegex(ValueError, "supermatrix"):
                reconstruct(folder, ["G", "F"], candidates, owners)
            with self.assertRaisesRegex(ValueError, "Repeated"):
                reconstruct(folder, ["F", "G"], candidates, dict(owners, b="Z"))

    def test_require_complete_checkpoint_and_score_bits(self):
        with TemporaryDirectory() as tmp:
            work = Path(tmp)
            (work/HITS).mkdir()
            files = {}
            for name in ("gene_names.txt", "gene_to_species.npy", "hit_queries.npy",
                         "hit_targets.npy", "hit_scores.npy"):
                path = work/HITS/name
                path.write_text(name)
                files[name] = dict(sha256=digest(path))
            manifest = dict(complete=True, files=files)
            self.assertEqual(len(hit_files(work, manifest)), 5)
            path.write_text("changed scores")
            with self.assertRaisesRegex(ValueError, "Changed"):
                hit_files(work, manifest)
            del files["hit_scores.npy"]
            with self.assertRaisesRegex(ValueError, "Incomplete"):
                hit_files(work, manifest)

    def test_partition_identity_and_count(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp)/"partition"
            path.write_text("a b\nc\n")
            first = group_check(path, set("abc"), 2)
            path.write_text("c\nb a\n")
            self.assertEqual(group_check(path, set("abc")), first)
            with self.assertRaisesRegex(ValueError, "group count"):
                group_check(path, set("abc"), 3)
            path.write_text("b\na b c\n")
            with self.assertRaisesRegex(ValueError, "universe"):
                group_check(path, set("abc"))

    def test_equal_counts_do_not_imply_equal_outputs(self):
        reference = dict(markers={"x":"a", "y":"b"}, hits={"scores":"s"},
                         outputs={"pairs":"a"}, candidates={"families":"a"},
                         accepted=50, pairs=20, partition="unchanged")
        rerun = deepcopy(reference)
        self.assertFalse(any(differences(reference, rerun).values()))
        rerun["outputs"]["pairs"] = "b"
        rerun["markers"] = {"x":"a", "z":"b"}
        changed = differences(reference, rerun)
        self.assertEqual(changed["markers"], ["y", "z"])
        self.assertEqual(changed["outputs"], ["pairs"])
        self.assertFalse(changed["pairs"])
        rerun["markers"] = {}
        with self.assertRaisesRegex(ValueError, "inventory"):
            differences(reference, rerun)
