import unittest
import numpy as np

import relationship_review as review


def summary():
    return dict(d_precision=.0001,d_recall=.003,d_f1=.001,d_gene_p=0.,
                min_rate_precision=-.002,min_rate_recall=-.002,error_reduction=.04)


class Review(unittest.TestCase):
    def test_guards(self):
        s = summary()
        self.assertFalse(review.extra(s))
        for k in ("d_precision","d_recall","d_f1"):
            self.assertIn("mean_"+k[2:],review.extra(dict(s,**{k:0.})))
        s["d_f1"] = .00099
        self.assertEqual(review.extra(s),["effect"])
        s["error_reduction"] = .05
        self.assertFalse(review.extra(s))
        s["d_gene_p"] = -.000001
        s["min_rate_recall"] = -.00201
        self.assertEqual(review.extra(s),["gene_precision","rate_recall"])

    def test_both_panels(self):
        mode = "seq"
        spec = review.project.policies(mode)
        a,b = [],[]
        for key in ("D","U"):
            for name in (*spec,"R138",review.CONTROL):
                r = dict(mode=mode,panel=key,policy=name,eligible=True,exclusions="none",**summary())
                a.append(r.copy())
                if name in spec:
                    b.append(r)
        self.assertIn("relationship_review.py",review.driver())
        rank,first = review.rank(mode,a,b)
        self.assertEqual(len(rank),25)
        self.assertEqual(first["policy"],"profile_20_move")
        smaller = next(r for r in b if r["policy"]==first["policy"] and r["panel"]=="U")
        smaller["d_recall"] = .00001
        self.assertEqual(review.rank(mode,a,b)[1]["policy"],"mean_relational_20_plain")
        for row in a:
            if row["panel"]=="D":
                row.update(eligible=False,exclusions="mean_precision")
        self.assertIsNone(review.rank(mode,a,b)[1])
        with self.assertRaises(ValueError):
            review.rank(mode,a[:-1],b)

    def test_readback_changes(self):
        def make(tp,fp,fn):
            row = dict(mode="seq",key="D1",view="intact",taxa=16,scale=1.,clustered=False,
                       gene_p=.78,gene_r=.87,gene_f1=.82)
            for prefix in ("","shared_","founder_","other_"):
                metrics = review.earlier.effects.metrics(tp,fp,fn)
                row.update({prefix+k:v for k,v in metrics.items()})
            return row
        prev,after = make(2,1,2),make(3,0,1)
        truth = np.array([1,1,1,1,0],bool)
        a,b = np.array([1,1,0,0,1],bool),np.array([1,0,1,1,0],bool)
        row = review.delta(after,prev,b,a,truth)
        self.assertEqual([row[k] for k in review.reg.ADJUST],[2,0,1,1])
        with self.assertRaises(ValueError):
            review.delta(after,prev,b,b,truth)
        with self.assertRaises(ValueError):
            review.delta(after,dict(prev,key="D0"),b,a,truth)
