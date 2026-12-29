import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import root_diagnosis as diag


class DiagnosticTest(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.path = Path(self.temp.name)
        self.original = self.path/"before"
        self.corrected = self.path/"after"
        for root in (self.original,self.corrected):
            phy = root/"out"/diag.PHY
            phy.mkdir(parents=True)
            (phy/"orthohmm_root_hogs.tsv").write_text("root_hog\tgenes\nf1\ta,b\nf2\tc\n")
            self.put(phy,["a\tA\tb\tB\thigh"]+["a\tA\tc\tC\tmedium"]*(root==self.original))
            diag.write(phy/"provenance_manifest.json",dict(membership_reconciliation=dict(
                       constraints=0,ortholog_pairs_removed=int(root==self.corrected))))

    def put(self,phy,entries):
        (phy/diag.CONF).write_text("gene_a\tspecies_a\tgene_b\tspecies_b\tconfidence\n"
                                   +"\n".join(entries)+"\n")
        (phy/diag.PAIR).write_text("gene_a\tspecies_a\tgene_b\tspecies_b\n"
                                   +"\n".join(t.rsplit("\t",1)[0] for t in entries)+"\n")

    def compare(self):
        def signature(root):
            return {str(Path(diag.PHY)/p):diag.digest(root/"out"/diag.PHY/p)
                    for p in (diag.PAIR,diag.CONF,"orthohmm_root_hogs.tsv")}
        with patch.object(diag,"products",signature):
            return diag.compare(self.original,self.corrected)

    def test_expected(self):
        self.assertEqual(self.compare(),dict(before=2,after=1,removed=1,confidence=["medium"]))

    def test_unsupported_other_changes(self):
        for rows in (["a\tA\tb\tB\tmedium"],["a\tA\tc\tC\tmedium"],
                     ["a\tA\tb\tB\thigh"]*2):
            self.put(self.corrected/"out"/diag.PHY,rows)
            with self.assertRaises(ValueError):
                self.compare()

    def test_changed_groups(self):
        (self.corrected/"out"/diag.PHY/"orthohmm_root_hogs.tsv").write_text(
            "root_hog\tgenes\nf1\ta,b,c\n")
        with self.assertRaises(ValueError):
            self.compare()

    def test_unpinned_build(self):
        with self.assertRaises(ValueError):
            diag.build(self.path,"other",self.path)
