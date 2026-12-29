import unittest
from itertools import product

import numpy as np

import exterior_review as study
import exterior_choice as choice
from exterior_review import rule


class Choice(unittest.TestCase):
    def test_reconstruction(self):
        self.assertIn("exterior_review.py",study.driver())
        signals = (.05,.06,.5,.6,.799,.8,.949,.95)
        evidence,expect = [],[]
        plans = rule.policies(True)
        for x,y in product(signals,repeat=2):
            for kind in ("join","add","mixed","split","outside","incomplete","none"):
                add = [(x,y)] if kind in ("join","add","mixed") else []
                drop = [(y,x)] if kind not in ("join","add") else []
                join = kind=="join"
                split = kind in ("split","outside","incomplete")
                seen = kind in ("split","outside")
                exterior = kind=="outside"
                expect.append([study.choose(spec,add,drop,join,split,seen,exterior) for spec in plans.values()])
                old = np.array([False]*len(add)+[True]*len(drop))
                a,b = np.array(add+drop).T
                yes,agree = rule.evidence.directions(old,a,b)
                one = np.where(old,np.minimum(a,b)<=.5,np.maximum(a,b)>=.5).all()
                evidence.append([join,split,seen,exterior,bool(add and drop),bool(add),agree[0],
                                 yes,yes and one,max(x,y)<.8])
        actual = np.stack([rule.decision(np.array(evidence),s,diagnostics=True) for s in plans.values()],axis=1)
        np.testing.assert_array_equal(actual,expect)

    def test_no_ablations(self):
        value = dict(eligible=True,d_precision=.01,d_recall=.03,d_f1=.02,error_reduction=.05,
                     d_gene_p=0.,d_gene_r=0.)
        panels = {k:(value,dict(d_precision=0.,d_recall=.001)) for k in "DU"}
        for spec in rule.policies(True).values():
            score = study.rank(spec,panels,panels)
            self.assertEqual(score["eligible"],not spec["ablate"])
        primary = next(iter(rule.policies().values()))
        for k,x in (("d_precision",0.),("d_recall",-1e-11),("d_f1",0.),("d_gene_r",-.002001)):
            paired = dict(panels,U=(dict(value,**{k:x}),{}))
            self.assertFalse(study.rank(primary,panels,paired)["eligible"])
        for error in (.04999,.05):
            paired = dict(panels,D=(dict(value,error_reduction=error,d_f1=.001999,d_gene_p=-.002),{}))
            self.assertEqual(study.rank(primary,panels,paired)["eligible"],error>=.05)

    def test_double_check(self):
        self.assertIn("scope_experiment.py",choice.driver())
        values = {}
        for panel in "DU":
            values[panel+"_baseline_pass"] = True
            for k in ("vs_R138_p","vs_R138_r","vs_J047_p","vs_J047_r","vs_J047_f",
                      "vs_J047_errors","vs_J047_d_gene_p","vs_J047_d_gene_r","lower_p","lower_r"):
                values[panel+"_"+k] = .001
        values.update(D_vs_J047_f=.002,U_vs_J047_errors=.05)
        for spec in rule.policies(True).values():
            self.assertEqual(choice.eligibility(values,spec)["eligible"],not spec["ablate"])
            for k,v in (("D_vs_J047_r",0.),("U_vs_J047_p",-1e-7),("U_lower_r",-1e-9),
                        ("D_vs_J047_f",.00199999),("U_vs_J047_errors",.049999),
                        ("D_baseline_pass",False),("U_vs_J047_d_gene_p",-.002001)):
                self.assertFalse(choice.eligibility(dict(values,**{k:v}),spec)["eligible"])
