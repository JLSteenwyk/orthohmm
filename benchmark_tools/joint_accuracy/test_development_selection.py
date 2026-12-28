"""Decisions are locked on D at the whole-history, not per-condition, level."""
from unittest import TestCase

import ancestry_readback
import development_selection as sel
import remote_predict


class SelectionTests(TestCase):
    def test_complete(self):
        for mode in sel.MODES:
            self.assertEqual(len(sel.plan("J006",mode)),58)
            for stage,fn in (("J010",ancestry_readback.expected),("J015",remote_predict.policies)):
                source = fn(mode)
                alt = sel.plan(stage,mode)
                self.assertEqual(set(source),set(alt))
                for k,v in alt.items():
                    sel.exact(source[k],v)

    def test_eligibility(self):
        sample = dict(founder_d_precision=0.,founder_d_f1=-.005,decision="check_strata")
        s = dict(stratum="scale",level=".87",d_precision=0.,d_f1=0.)
        self.assertEqual(sel.decision("J010","phy","contrast",sample,[s])[0],"ablation")
        self.assertEqual(sel.decision("J010","phy","tree",sample,[s])[0],"eligible")
        self.assertEqual(sel.decision("J015","phy","sparse",sample,[s])[0],"eligible")
        for f,d in (("d_precision",-1e-12),("d_f1",-.00501)):
            self.assertEqual(sel.decision("J015","phy","sparse",sample,[dict(s,**{f:d})])[0],"reject")
        self.assertEqual(sel.decision("J015","phy","sparse",dict(sample,founder_d_precision=-.01),[])[0],
                         "reject")

    def test_preference(self):
        def row(stage,policy,p,f):
            return dict(stage=stage,policy=policy,min_d_precision=p,d_f1=f,
                        method=sel.plan(stage,"seq")[policy]["method"],mode="seq",state="eligible")
        a = row("J006","direct_c200_m900",.02,.021)
        b = row("J015","augmented_linked_t50_b00",.01999,.04)
        x = row("J010","contrast_base_t50_b00",.02,.021)
        for entries in ([a,b,x],[x,b,a]):
            self.assertEqual(sel.select(entries,"seq")["stage"],"J006")
            self.assertEqual(sel.select(entries,"phy")["policy"],"R138")
        self.assertEqual(sel.select([dict(a,state="reject"),x,b],"seq")["stage"],"J010")
        self.assertEqual(sel.select([dict(a,state="reject")],"seq")["policy"],"R138")

    def test_numerical(self):
        with self.assertRaises(ValueError):
            sel.exact(dict(precision=".99999999999999"),dict(precision=1.))
        with self.assertRaises(ValueError):
            sel.unique([dict(id="a")]*2,("id",))
        sel.exact(dict(precision=".0000000001"),dict(precision=1e-10))
