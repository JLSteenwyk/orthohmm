import tempfile
from pathlib import Path
import unittest

import numpy as np

from joint_gates import DELTAS,paired,screen
from test_effects import example
from witness_cases import DEV
from witness_extract import VIEWS
from witness_features import SETS
from witness_readback import trial


def balanced():
    out = []
    for i,key in enumerate(DEV):
        for view in VIEWS:
            d = {k:.005 if i<4 else .001 for k in DELTAS}
            out.append(dict(**d,mode="seq",key=key,view=view,taxa=16 if i<4 else 24,
                  scale=i%2,clustered=i%3==0,precision=.91,recall=.86,f1=.887,
                  added_tp=70,added_fp=8,lost_tp=43,removed_fp=21,tp=8200,fp=800,fn=1200))
    return out


class Screens(unittest.TestCase):
    def test_equal(self):
        rows = balanced()
        decision,detail,bounds = screen(rows,DEV)
        self.assertEqual(decision["decision"],"check_strata")
        self.assertAlmostEqual(decision["d_f1"],.003)
        self.assertAlmostEqual(decision["error_reduction"],40/2040)
        self.assertEqual(len(detail),10)
        self.assertEqual(bounds[0]["positive"],8)
        self.assertGreater(bounds[0]["upper"]-bounds[0]["lower"],.002)
        self.assertEqual(paired(rows[::-1],DEV),bounds)
        for r in rows:
            if r["view"]=="both":
                r["d_precision"]=-.00001
        out = screen(rows,DEV)[0]
        self.assertGreater(out["d_precision"],0.)
        self.assertEqual(out["decision"],"reject")
        self.assertEqual(out["reasons"],"condition_precision")

    def test_effect(self):
        rows = balanced()
        for r in rows:
            r["d_f1"]=.001
        self.assertEqual(screen(rows,DEV)[0]["reasons"],"effect")
        for r in rows:
            r["added_tp"]=280
        self.assertEqual(screen(rows,DEV)[0]["decision"],"check_strata")
        for r in rows:
            r["d_recall"]=0.
        self.assertEqual(screen(rows,DEV)[0]["reasons"],"mean_recall")
        with self.assertRaises(ValueError):
            screen(rows[:-1],DEV)
        rows[-1]["mode"]="phy"
        with self.assertRaises(ValueError):
            screen(rows,DEV)

    def test_grid(self):
        with tempfile.TemporaryDirectory() as td:
            for mode in ("seq","phy"):
                obs,_ = example(mode)
                obs.rates = {"taxa":9,"rate":.4,"clustered":False}
                for m in SETS:
                    np.save(Path(td)/f"unit-none-{m}.npy",np.array([1.,.7,.2,.94,.96,.97,.98,.9]))
                result = list(trial(obs,Path(td)))
                self.assertEqual(len(result),58)
                self.assertEqual(result[0]["policy"],"R138")
                self.assertEqual(result[0]["d_precision"],0.)


if __name__=="__main__":
    unittest.main()
