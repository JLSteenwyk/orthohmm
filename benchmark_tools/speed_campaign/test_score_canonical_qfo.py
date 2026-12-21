import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from score_canonical_qfo import TREE, identity, submission, digest


class FreshScoring(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.run = Path(temp.name)
        code = self.run/"example.py"
        code.write_text("pass")
        meta = dict(package=temp.name, code={code.name:digest(code)}, job="1",
                    cpus=list(range(32)), inputs=list(range(78)))
        (self.run/"manifest.json").write_text(json.dumps(meta))
        folder = self.run/"out"/TREE
        folder.mkdir(parents=True)
        self.path = folder/"provenance_manifest.json"
        self.results = dict(ortholog_pairs=1, checkpoint_hits=0,
                            remapped_checkpoint_hits=0, species_tree_checkpoint_hit=False)
        self.path.write_text(json.dumps(dict(results=self.results)))
        self.native = folder/"orthohmm_pairwise_orthologs.tsv"
        self.native.write_text("gene_a\tspecies_a\tgene_b\tspecies_b\nsp|Q8R2U6|B\tY\tsp|A0A024RBG1|A\tX\n")
        self.submitted = self.run/"pairs.qfo.tsv"
        self.submitted.write_text("A0A024RBG1\tQ8R2U6\n")
        self.scores = dict(command=["scorer"], conversion=dict(written_pairs=1, total_pairs=1,
                           retained_pairs=1, removed_mapping_pairs=0))

    def check(self, evidence):
        pairs = dict(path=str(self.submitted), bytes=self.submitted.stat().st_size,
                     sha256=digest(self.submitted))
        pre = dict(command=["scorer"], stage=dict(filtered_pairs=pairs),
                   retained_pairs=1, total_pairs=1)
        (self.run/"scoring_preflight.json").write_text(json.dumps(pre))
        return submission(self.run, self.scores, evidence)

    def test_reuse(self):
        for key in ("checkpoint_hits", "remapped_checkpoint_hits", "species_tree_checkpoint_hit"):
            self.path.write_text(json.dumps(dict(results={**self.results, key:1})))
            with self.assertRaisesRegex(ValueError, "reused"):
                identity(self.run)

    def test_build_changed(self):
        (self.run/"example.py").write_text("changed")
        with self.assertRaisesRegex(ValueError, "build"):
            identity(self.run)

    def test_submission_and_wrong_accession(self):
        evidence = identity(self.run)
        self.assertEqual(self.check(evidence)["retained_pairs"], 1)
        self.submitted.write_text("A0A024RBG1\tQ8R2U7\n")
        with self.assertRaisesRegex(ValueError, "conversion"):
            self.check(evidence)

    def test_missing_or_changed_pairs(self):
        evidence = identity(self.run)
        self.native.write_text("")
        with self.assertRaisesRegex(ValueError, "Inference changed"):
            self.check(evidence)
        self.scores["conversion"]["retained_pairs"] = 0
        with self.assertRaisesRegex(ValueError, "submission"):
            self.check(evidence)
