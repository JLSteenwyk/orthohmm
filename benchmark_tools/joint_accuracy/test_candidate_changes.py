import unittest
from itertools import product
import numpy as np

import candidate_changes as c


class Changed(unittest.TestCase):
    def test_all_eight(self):
        a,b,y = np.array(list(product((False,True),repeat=3))).T
        masks = c.outcomes(a,b,y,np.zeros(8))
        counts = c.counts(masks,True)
        self.assertEqual(set(counts),set(c.COUNTS))
        self.assertEqual(set(counts.values()),{1})
        self.assertFalse(any(m[0] for m in masks.values()))
        for label in c.CATEGORIES:
            i, = np.flatnonzero(masks[label])
            self.assertEqual(bool(y[i]),label.endswith("tp") or label=="missed")
        helpful = c.outcomes(a,b,y,np.where(b,1,-1))
        self.assertFalse(any(v.any() for k,v in helpful.items() if k.startswith("indirect")))

    def test_totals(self):
        row = dict(mode="seq",scale=.5,by="locus",level="mixed",**dict.fromkeys(c.COUNTS,3))
        x = c.aggregate([row,row,dict(row,scale=.9)])
        self.assertEqual(len(x),2)
        self.assertEqual(x[0]["removed_fp"],6)
