import json
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

from protected_markers import copy_raw, digest, read, verify_genes


class RawTreeReplay(TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.donor = Path(temp.name)/"donor"
        self.output = Path(temp.name)/"trial"
        for name in ("checkpoints", "gene_trees"):
            (self.donor/name).mkdir(parents=True)
        raw = self.donor/"gene_trees/F.raw.nwk"
        raw.write_text("(a,b,c);")
        checkpoint = dict(family_id="F", genes=list("abc"), status="complete",
                          gene_tree_support_mode="legacy", tree_input_sha256="original",
                          raw_tree_sha256=digest(raw), species_tree_sha256="old")
        (self.donor/"checkpoints/F.json").write_text(json.dumps(checkpoint))
        (self.donor/"gene_trees/F.rooted.nwk").write_text("old root")
        copy_raw(self.donor, self.output)
        species = self.output/"species_tree.rooted.nwk"
        species.write_text("((x,y),z);")
        self.record = self.output/"checkpoints/F.json"
        checkpoint["species_tree_sha256"] = digest(species)
        for key, suffix in (("rooted", "rooted"), ("annotated", "reconciled")):
            path = self.output/("gene_trees/F."+suffix+".nwk")
            self.assertFalse(path.exists())
            path.write_text(suffix)
            checkpoint[key+"_tree_sha256"] = digest(path)
        self.record.write_text(json.dumps(checkpoint))
        self.summary = dict(reconciled_families=1, checkpoint_hits=1,
                            remapped_checkpoint_hits=0, species_tree_checkpoint_hit=False)

    def verify(self, **options):
        return verify_genes(self.donor, self.output, dict(self.summary, **options), self.summary)

    def test_copies_independent_raw_files_only(self):
        self.assertEqual(len(self.verify()), 64)
        self.assertEqual(read(self.donor/"checkpoints/F.json")["species_tree_sha256"], "old")
        raw = Path("gene_trees/F.raw.nwk")
        self.assertFalse((self.donor/raw).samefile(self.output/raw))

    def test_rejects_partial_reuse_remapping_and_cached_markers(self):
        for option in (dict(checkpoint_hits=0), dict(remapped_checkpoint_hits=1),
                       dict(species_tree_checkpoint_hit=True)):
            with self.subTest(option=option), self.assertRaisesRegex(ValueError, "reuse"):
                self.verify(**option)

    def test_require_fresh_species_tree_binding(self):
        (self.output/"species_tree.rooted.nwk").write_text("(x,(y,z));")
        with self.assertRaisesRegex(ValueError, "checkpoint"):
            self.verify()

    def test_detect_changed_tree_or_inputs(self):
        record = read(self.record)
        for key in ("tree_input_sha256", "raw_tree_sha256", "gene_tree_support_mode", "genes"):
            self.record.write_text(json.dumps({**record, key:"changed"}))
            with self.subTest(key=key), self.assertRaisesRegex(ValueError, "Different gene"):
                self.verify()
        self.record.write_text(json.dumps(record))
        for suffix in ("raw", "rooted", "reconciled"):
            path = self.output/("gene_trees/F."+suffix+".nwk")
            old = path.read_bytes()
            path.write_text("different")
            with self.subTest(suffix=suffix), self.assertRaisesRegex(ValueError, "hash mismatch"):
                self.verify()
            path.write_bytes(old)
