import unittest

import scope_review as r
import scope_choice as independent
from test_mixed_review import mock


class Rules(unittest.TestCase):
    def setUp(self):
        self.main = dict(eligible=True,exclusions="none",d_f1=.002,error_reduction=.06,
                         min_rate_recall=0.,d_gene_p=0.,d_gene_r=0.,
                         founder_d_precision=0.,other_d_precision=0.)
        self.strata = [dict(stratum="scale",d_precision=0.),dict(stratum="scale",d_precision=.01)]

    def test_strict(self):
        self.assertIn("scope_review.py",r.driver())
        for k in ("min_rate_recall","d_gene_p","d_gene_r","founder_d_precision","other_d_precision"):
            s = dict(self.main,**{k:-1.e-12})
            r.extra(s,self.strata)
            self.assertFalse(s["eligible"])
        s = dict(self.main,eligible=False,exclusions="condition_precision")
        r.extra(s,self.strata)
        self.assertFalse(s["eligible"])
        self.assertIn("condition_precision",s["exclusions"])
        s = self.main.copy()
        r.extra(s,[dict(self.strata[0],d_precision=-1.e-14),self.strata[1]])
        self.assertFalse(s["eligible"])
        self.assertEqual(s["exclusions"],"min_rate_precision")
        with self.assertRaises(ValueError):
            r.extra(s,self.strata[:1])

    def test_effect(self):
        for f,gain,ok in ((.002,.06,True),(.00199,.09999,False),(.0001,.1,True),(0,.1,False)):
            s = dict(self.main,d_f1=f,error_reduction=gain)
            r.extra(s,self.strata)
            self.assertEqual(s["eligible"],ok)

    def test_ranking(self):
        plans = r.gate.policies("seq")
        scores = {(k,l):dict(eligible=True,d_precision=.03,d_recall=.01,d_f1=.025,exclusions="none")
                  for k in plans for l in r.PANELS}
        self.assertEqual(r.tradeoff("seq",plans,scores)[1]["policy"],"agree_50")
        scores["sqrt_90_veto","U"]["d_f1"] = .03
        self.assertEqual(r.tradeoff("seq",plans,scores)[1]["policy"],"agree_50")
        scores["sqrt_90_veto","D"]["d_f1"] = .03
        self.assertEqual(r.tradeoff("seq",plans,scores)[1]["policy"],"sqrt_90_veto")
        for p in scores.values():
            p.update(eligible=False,exclusions="effect")
        self.assertIsNone(r.tradeoff("seq",plans,scores)[1])

    def test_separate_eligibility(self):
        self.assertIn("scope_choice.py",independent.driver())
        for panel in ("D","U"):
            rows = mock(panel)
            for field in ("d_precision","d_recall","other_d_precision","founder_d_precision",
                          "d_gene_r","d_gene_p","d_f1"):
                for v in (-.002,-1e-8,0.,.001,.1):
                    data = [dict(row,**{field:v}) if row["scale"] else row for row in rows]
                    summary,strata,_ = r.review.panel(data,panel)
                    r.extra(summary,strata)
                    summary["eligible"] = str(summary["eligible"])
                    r.reg.exact(summary,independent.independent(data,panel))
            with self.assertRaises(ValueError):
                independent.independent([dict(r,scale=1.) for r in rows],panel)
