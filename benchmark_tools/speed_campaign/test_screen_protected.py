import json
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

from protected_cli import select, GENE, MARKER
from screen_protected import TREE, verify_policy


class PolicyChecks(TestCase):
    def test_alignment_selection_by_role_only(self):
        args = ["mafft", "--thread", "1", "--auto", "--anysymbol", "family.faa"]
        self.assertEqual(select(args, MARKER), args)
        self.assertEqual(select(args, GENE),
                         ["mafft", "--thread", "1", "--retree", "2", "--maxiterate", "2",
                          "--anysymbol", "family.faa"])
        self.assertEqual(select(["FastTree"], "gene-tree inference"), ["FastTree"])
        with self.assertRaisesRegex(ValueError, "one-thread"):
            select(["mafft", "--thread", "4", "--auto", "--anysymbol", "family.faa"], GENE)

    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.run = self.root/"protected"
        rows = []
        for role, component, arm in ((MARKER, "species_tree_inference", "exact"),
                                     (GENE, ".", "retree_two")):
            for name in ("alignments", "candidate_fastas"):
                for work in (self.root/arm, self.run):
                    file = work/TREE/component/name/"F.faa"
                    file.parent.mkdir(parents=True)
                    file.write_text(role)
            command = select(["mafft", "--thread", "1", "--auto", "--anysymbol", str(file)], role)
            rows.append(dict(command=command, role=role))
        for name in ("species_tree_inference/species_tree_alignment.faa", "species_tree.rooted.nwk",
                     "species_tree_inference/species_tree.raw.nwk", "gene_trees/F.raw.nwk"):
            arm = "retree_two" if name.startswith("gene_trees") else "exact"
            for work in (self.root/arm, self.run):
                file = work/TREE/name
                file.parent.mkdir(exist_ok=True)
                file.write_text(name)
        self.log = self.run/"out/protected.jsonl"
        self.log.write_text("".join(json.dumps(r)+"\n" for r in rows))

    def test_same_family_as_marker_and_gene(self):
        self.assertEqual(len(verify_policy(self.run, self.root, "mafft")), 64)

    def test_reject_wrong_missing_or_duplicate_command(self):
        original = self.log.read_text()
        for changed in (original.replace("--auto", "--bogus"), original.splitlines()[0], original*2):
            self.log.write_text(changed)
            with self.assertRaisesRegex(ValueError, "command"):
                verify_policy(self.run, self.root, "mafft")

    def test_reject_product_substitution(self):
        for name in ("species_tree.rooted.nwk", "gene_trees/F.raw.nwk",
                     "alignments/F.faa", "species_tree_inference/candidate_fastas/F.faa"):
            path = self.run/TREE/name
            before = path.read_bytes()
            path.write_text("unexpected")
            with self.assertRaises(ValueError):
                verify_policy(self.run, self.root, "mafft")
            path.write_bytes(before)
