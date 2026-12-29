import unittest
from types import SimpleNamespace
from tempfile import TemporaryDirectory
from pathlib import Path

import numpy as np

import empirical_archive as archive
from common import write

m = archive.metrics


def expected(endpoint,data):
    return dict(endpoint=endpoint,units=len(data),counts_sha=m.raw_score.sufficient(data),
                **m.raw_score.summary(endpoint,data))


class EmpiricalTests(unittest.TestCase):
    def test_complete_catalogue(self):
        paths = {archive.recovery(s,k) for s in archive.SOURCES for k in archive.cli.MODES}
        self.assertEqual(8,len(paths))
        self.assertEqual(1,sum(p.parent.name=="production" for p in paths))
        with self.assertRaises(ValueError):
            archive.recovery("ob","missing")

    def test_masks_and_singletons(self):
        genes = {g:i for i,g in enumerate("abcde")}
        rows = m.gene_overlap([({"a","b","c"},{"d"})],genes,np.array([1,1,0,1,1]))
        self.assertAlmostEqual(rows["retain"]["pair_precision"],1/3)
        self.assertAlmostEqual(rows["retain"]["pair_recall"],1/3)
        self.assertAlmostEqual(rows["retain"]["precision"],7/9)
        self.assertAlmostEqual(rows["omit"]["precision"],2/3)
        self.assertEqual(rows["retain"]["missing_genes"],0)
        self.assertEqual(rows["omit"]["missing_genes"],1/3)

    def test_root_membership_not_native_pairs(self):
        ref = m.reference.Reference("SwissTrees",[("a",0,1,True,False),("a",1,2,False,False)],
                                    np.arange(3))
        d = SimpleNamespace(n=3,name="qfo",refs=[ref])
        for pairs,key in [(None,(1,1,0,1.)),(np.array([1]),(1,0,0,1.)),(np.array([],int),(0,0,1,1.))]:
            rows,genes,_ = m.measure(d,None,np.zeros(3,int),pairs,{ref.name:expected(ref.name,[key])})
            self.assertEqual({},genes)
            self.assertEqual(tuple(rows[0][k] for k in m.RAW),key[:3])

    def test_changed_unit_order_same_mean(self):
        data = [(1,2,3,1.),(2,1,0,1.)]
        direct = expected("SwissTrees",data)
        with self.assertRaisesRegex(ValueError,"per-unit"):
            m.validate_units("SwissTrees",data[::-1],direct,direct)

    def test_bad_precision(self):
        a,b = {"precision":.98},{"precision":.98-1e-15}
        m.check_axes(a,b,("precision",),tolerance=1e-14)
        with self.assertRaises(ValueError):
            m.check_axes(a,b,("precision",))
        with self.assertRaises(ValueError):
            m.check_axes({"p":0},{"p":np.nan},("p",))

    def test_pillar_ignores_outsiders(self):
        with TemporaryDirectory() as temp:
            folder = Path(temp)
            write(folder/"reference_groups.json",dict(p=["a","b"],q=["c","d"]))
            d = SimpleNamespace(name="ygob",names=list("abcde"),n=5)
            direct = expected("YGOB",[(1,1,0,1.),(0,1,1,1.)])
            rows,_,_ = m.measure(d,SimpleNamespace(folder=folder),np.array([0,0,0,1,0]),
                                 None,{"YGOB":direct})
            self.assertEqual(rows[0]["precision"],1/3)
            self.assertEqual(rows[0]["recall"],.5)

    def test_misordered_checkpoint(self):
        with TemporaryDirectory() as temp:
            folder = Path(temp)
            path = folder/"out"/archive.cli.CHECKPOINT
            path.mkdir(parents=True)
            (path/"gene_names.txt").write_text("a\nb\n")
            np.save(path/"gene_to_species.npy",np.arange(2))
            with self.assertRaisesRegex(ValueError,"Different index"):
                archive.predictions(folder,SimpleNamespace(names=["b","a"]),"seq","control")

    def test_missing_one_arm(self):
        with self.assertRaises(ValueError):
            archive.one("R493_deltas",mode="not applicable")
        with self.assertRaises(ValueError):
            archive.one("R493_deltas",mode="phy")
        with self.assertRaisesRegex(ValueError,"Archive differs"):
            archive.same({"abc":1},{"abc":"0"})
