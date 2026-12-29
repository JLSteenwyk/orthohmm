from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
import unittest

from common import digest,read,write
import paired_series as series
import relation_panels as plan


class Registration(unittest.TestCase):
    def test_independent_design(self):
        self.assertIn("paired_series.py",series.driver(plan))
        specs = [plan.specification(k) for k in sum(plan.KEYS.values(),())]
        self.assertEqual(len({r["seed"] for r in specs}),20)
        self.assertEqual(sorted({r["taxa"] for r in specs}),[19,21,22,26,29,31])
        self.assertEqual([series.preceding(plan,k) for k in plan.KEYS],[None,"W","B"])
        for key in ("T0","V1","H6","U0","D7","W8","W01","C8"):
            with self.assertRaises(ValueError):
                plan.specification(key)
        with TemporaryDirectory() as tmp,patch.object(series,"HERE",Path(tmp)):
            for stage in plan.KEYS:
                with self.assertRaisesRegex(ValueError,"No transfer approved"):
                    series.authorize(plan,stage)
            p = Path(tmp)/"J040_B_attempts.json"
            mapping = dict.fromkeys(plan.KEYS["B"],"J040-B0")
            write(p,mapping)
            with self.assertRaisesRegex(ValueError,"Invalid trial"):
                series.verified_names(plan,"B")

    def test_no_replacement_or_promotion(self):
        request = dict(training="D+U-nested",readback="J039-selection",stage="W",
                       approved=["phy"],digest="test",review="reviewed")
        proof = dict(choice=dict(phy={"mode":"phy"},seq=None))
        self.assertEqual(series.approval(plan,"W",request,proof,"test"),("phy",))
        for key,value in (("training","D+U"),("stage","B"),("approved",["seq"]),
                          ("approved",[]),("digest","other"),("review","")):
            with self.assertRaises(ValueError):
                series.approval(plan,"W",dict(request,**{key:value}),proof,"test")
        receipt = dict(stage="W",keys=plan.KEYS["W"],decisions=[
                      dict(mode="seq",status="review"),dict(mode="phy",status="reject")])
        after = dict(request,stage="B",readback="J040-W-review")
        with self.assertRaises(ValueError):
            series.approval(plan,"B",after,receipt,"test")
        after.update(approved=["seq"])
        self.assertEqual(series.approval(plan,"B",after,receipt,"test"),("seq",))
        with self.assertRaises(ValueError):
            series.approval(plan,"B",after,dict(receipt,keys=plan.KEYS["C"]),"test")

    def test_omission_check(self):
        for mode in ("phy","seq"):
            key = "d_recall" if mode=="seq" else "other_d_precision"
            rows = [dict(mode=mode,scale=.42 if i%2==0 else 1.08,**{key:-.0002}) for i in range(8)]
            if mode=="seq":
                for r in rows[1::2]:
                    r[key] = .1
            result = dict(status="review",reasons="none")
            plan.additional("W",rows,result)
            self.assertEqual(result["status"],"reject")
            self.assertLess(result["risk_max_omit"],0.)
            self.assertIn("repeated",result["reasons"])
            for r in rows[2:]:
                r[key] = .00001
            rows[1][key] = .00001
            result = dict(status="review",reasons="none")
            plan.additional("W",rows,result)
            self.assertEqual(result["status"],"review")
            self.assertLess(result["risk_mean"],0.)
            self.assertGreater(result["risk_max_omit"],0.)

    def test_only_unit_seed(self):
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            spec = dict(key="unit",taxa=8,seed=59341,model="jtt",rate=.6,clustered=False)
            kinds = ("marker",)*9+("ancient","mixed")
            views = series.prior.plan.prior.reproducible(folder/"panel",spec,kinds)
            write(folder/"inputs.json",views)
            source = folder/"panel/history.json"
            history = read(source)
            with patch.object(series.validation.audit,"read_arms",return_value={("seq","control"):42}):
                a = list(series.evidence(folder,False,history,digest(source)))
                self.assertEqual([item[0] for item in a],list(series.gates.VIEWS))
                self.assertEqual(set(a[3][1].owners),a[3][2])
                with self.assertRaisesRegex(ValueError,"masks"):
                    list(series.evidence(folder,False,history,"wrong"))
