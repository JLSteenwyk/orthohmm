"""Stress test controls, using small seeds outside all named panels."""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

import stress_runs as run
from stress_runs import sh


class StressTests(unittest.TestCase):
    def test_order(self):
        specs = [sh.design(key) for key in sh.KEYS]
        self.assertEqual(len(set(s["seed"] for s in specs)),8)
        self.assertEqual(len({(x["taxa"],x["model"],x["rate"]) for x in specs}),8)
        for attr in ("taxa","model","rate"):
            for v in {s[attr] for s in specs}:
                self.assertEqual(sum(run.order(s["key"])[0]=="phy" for s in specs if s[attr]==v),2)
        for key in ("D1","U9","U00","V0"):
            with self.assertRaises(ValueError):
                sh.design(key)

    def test_nested_truth(self):
        b = sh.Branch
        node = b("S",0,(b("D",.2,(b("S",.2,(b("a",.1),b("b",.1))),
                                     b("S",.2,(b("c",.1),b("d",.1))))),b("z",.3)))
        truth = sh.speciation_pairs(node,{g:(i,0) for g,i in zip("abcdz","xyxyw")})
        self.assertEqual(truth,{("a","b"),("c","d"),*((g,"z") for g in "abcd")})
        self.assertEqual(sh.independent(sh.newick(node,True))[1],truth)
        with self.assertRaises(ValueError):
            sh.speciation_pairs(node,{g:("x",0) for g in "abcdz"})

    def test_repeat(self):
        spec = dict(key="unit",seed=88115,taxa=9,model="vt",rate=.59,clustered=False)
        kinds = ["marker"]*6+["mixed","recent","ancient"]
        with TemporaryDirectory() as td:
            state = np.random.get_state()
            a = sh.generate(Path(td)/"a",spec,kinds)
            restored = np.random.get_state()
            self.assertEqual(state[2:],restored[2:])
            np.testing.assert_array_equal(state[1],restored[1])
            try:
                np.random.seed(14)
                b = sh.generate(Path(td)/"b",spec,kinds)
            finally:
                np.random.set_state(state)
            self.assertEqual(a["truth_sha256"],b["truth_sha256"])
            owners = run.jr.case_inputs(a)[3]
            case = run.reference(a,owners)
            summary = run.summarize(a,case)
            self.assertGreater(summary["varying"],3)
            self.assertEqual(summary["genes"],len(owners))
            self.assertGreater(summary["postroot_paralogs"],0)
            self.assertEqual(len(case.truth),a["pairs"])
            bad = dict(owners)
            bad[next(iter(bad))]="other"
            with self.assertRaises(ValueError):
                run.reference(a,bad)
            with self.assertRaises(ValueError):
                run.reference(dict(a,truth_sha256="wrong"),owners)

    def test_second_substitution_model(self):
        spec = dict(key="test",seed=8711,taxa=6,model="pmb",rate=.76)
        root,loc = sh.family(spec,9,"mixed",*sh.background(spec))
        self.assertIsNotNone(root)
        self.assertEqual(sh.proteins(root,spec,loc),sh.proteins(root,spec,loc))


if __name__=="__main__":
    unittest.main()
