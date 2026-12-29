import unittest
import mixed_selection as s
from test_mixed_review import mock


class SelectionTests(unittest.TestCase):
    def test_independent(self):
        self.assertIn("mixed_selection.py",s.driver())
        self.assertEqual(len(set(s.WINDOWS)),40)
        for letter in ("D","U"):
            data = mock(letter)
            for field,shift in (("d_precision",.5),("d_recall",-.012),("d_gene_p",-.2),
                     ("founder_d_precision",-.1),("founder_d_f1",-.02),
                     ("d_precision",-.001),("d_f1",-.0001),("d_f1",.00015)):
                rows = [dict(r,**{field:shift}) if r["scale"] else r for r in data]
                expected = s.review.panel(rows,letter)[0]
                expected["eligible"] = str(expected["eligible"])
                s.reg.exact(expected,s.independent(rows,letter=="D"))

    def test_decode(self):
        key,view,m = "U0","stress","phy"
        spec = s.cases.shift.study.trials.sh.design(key)
        sample = dict(mode=m,key=key,view=view,policy="R138",taxa=spec["taxa"],
                   clustered="False",scale=spec["rate"],edits=0,**dict.fromkeys(s.reg.ADJUST,0))
        for name in s.GENES:
            sample[name] = .91
            sample["d_"+name] = 0.
        prior = {}
        for a,b,c,label in [(17,3,9,""),(17,3,9,"shared_"),(9,3,4,"founder_"),(8,0,5,"other_")]:
            scores = s.reg.effects.metrics(a,b,c)
            prior.update({label+k:v for k,v in scores.items()})
            sample.update({label+"d_"+k:0. for k in s.gates.RATIOS})
        sample.update(prior)
        controls = {(key,view,m,"R138",tag):prior for tag in ("shared","observed")}
        read = s.decode(sample,m,controls,sample)
        self.assertEqual(read["d_precision"],0.)
        for field in ("added_tp","precision","tp","shared_fn","other_f1","d_gene_p"):
            bad = dict(sample,**{field:sample[field]+1})
            with self.assertRaises(ValueError):
                s.decode(bad,m,controls,sample)
