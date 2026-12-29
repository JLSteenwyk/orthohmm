from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import mixed_confirmation as review
from mixed_confirmation import plan
from test_mixed_review import mock


class ConfirmTests(unittest.TestCase):
    def test_rules(self):
        self.assertIn("mixed_apply.py",review.driver())
        all_keys = sum(plan.KEYS.values(),())
        specs = [plan.specification(k) for k in all_keys]
        self.assertEqual(len(specs),20)
        self.assertEqual(len(set(r["seed"] for r in specs)),20)
        self.assertTrue(all(k not in plan.lock.cases.KEYS for k in all_keys))
        for invalid in ("U0","D0","T00","T8","X0"):
            with self.assertRaises(ValueError):
                plan.specification(invalid)
        manifest = dict(training="D+U",stage="T",readback="J024-selection",digest="abc",
                       review="tested",approved=["phy"])
        data = dict(choice={"phy":{"mode":"phy"},"seq":None})
        self.assertEqual(plan.permission("T",data,manifest,"abc"),("phy",))
        for key,value in (("training","D"),("stage","V"),("readback","J017-stress"),("review",""),
                          ("digest","old"),("approved",["seq"]),("approved",["phy","phy"])):
            with self.assertRaises(ValueError):
                plan.permission("T",data,dict(manifest,**{key:value}),"abc")
        receipt = dict(stage="T",decisions=[dict(mode="phy",status="reject")])
        with self.assertRaises(ValueError):
            plan.permission("V",receipt,dict(manifest,stage="V",readback="J025-review"),"abc")

    def test_reproduce_only_test_seed(self):
        with TemporaryDirectory() as path:
            spec = dict(key="unit",seed=1819,model="jtt",taxa=6,rate=.8)
            kinds = ("marker",)*7+("mixed","recent","single","ancient")
            item, = plan.reproduce(Path(path)/"example",spec,kinds)
            case = plan.stress.reference(item,plan.jr.case_inputs(item)[3])
            self.assertGreater(len(case.truth),20)

    def test_noncompensation(self):
        data = mock("U")
        for i,r in enumerate(data):
            r.update(model="lg" if i%4<2 else "jtt",d_coverage=.0001,prior_precision=.91,
                  prior_recall=.96,prior_f1=.93,prior_fp=100,prior_fn=200,fp_ancestral=20,
                  fp_recent=40,fp_unrelated=0)
        keys = tuple(row["key"] for row in data)
        self.assertEqual(review.stress_summary(data,keys)[0]["status"],"review")
        for k,v in (("d_gene_p",-.001),("founder_d_precision",-.0001),("d_recall",0.)):
            rows = [dict(r,**{k:v}) for r in data]
            self.assertEqual(review.stress_summary(rows,keys)[0]["status"],"reject")
        data[0]["d_recall"]=-.02
        self.assertEqual(review.stress_summary(data,keys)[0]["status"],"reject")
