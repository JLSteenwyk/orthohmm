import unittest
import numpy as np

from search_audit import hits_for
from test_ancestry_truth import constructed


class Misses(unittest.TestCase):
    def test_routes(self):
        obs = constructed("seq")
        obs.case.origins.update(dict(zip(obs.names,[(i,0) for i in [0,0,1,1,2,2,3,3,3]])))
        obs.rates = dict(rate=.5,taxa=9)
        # Missing cd,ef. cd nominated but weak; ef absent despite passing.
        cand = np.zeros((9,9),np.bool_)
        sig = np.zeros((9,9),np.uint8)
        cand[2,3] = True
        sig[2,3] = 2
        sig[5,4] = 3
        sig[0,8] = 3
        sig[3,3] = 3
        a,b = hits_for(obs,cand,sig)
        self.assertEqual(a[0]["fn"],2)
        self.assertEqual(a[0]["scored_weak"],1)
        self.assertEqual(a[0]["prefilter"],1)
        self.assertEqual(b[0]["added_tp"],1)
        self.assertEqual(b[0]["added_fp"],1)
        self.assertEqual(b[0]["unrelated"],1)
        self.assertEqual(b[1]["added_tp"],2)
        cand[5,4]=True
        a,b = hits_for(obs,cand,sig)
        self.assertEqual(a[0]["significant"],1)
        self.assertEqual(a[0]["prefilter"],0)
        self.assertEqual(b[0]["added_tp"],0)
        # One direction weak, the other above the cutoff but unscored.
        sig[3,2]=3
        self.assertEqual(hits_for(obs,cand,sig)[0][0]["prefilter"],1)


if __name__=="__main__":
    unittest.main()
