import unittest
import numpy as np

from remote_audit import reach,verify_scores
from test_ancestry_truth import constructed


class Check(unittest.TestCase):
    def test_reorder(self):
        scores = np.arange(25).reshape(5,5)
        category = np.array([[0,3,1],[1,0,3],[3,3,0]])
        remap = np.array([1,2,0])
        pos = np.array([4,1,3])
        q = np.array([1,2])
        values = np.array([8,9])
        sig = np.array([True,False])
        verify_scores(q,values,sig,pos,remap,scores,category)
        with self.assertRaises(ValueError):
            verify_scores(q,values,sig,pos,remap[::-1],scores,category)

    def test_reach(self):
        obs = constructed("seq")
        obs.case.origins.update(dict(zip(obs.names,[(0,0),(0,0),(0,1),(0,1),(1,0),(1,0),
                                                      (2,0),(2,0),(2,0)])))
        d = obs.design
        d.scopes.local = d.group
        d.scopes.local_ok = np.ones(5,bool)
        bounds = reach(obs,d.scopes.wide,np.array([21,41]))
        self.assertEqual(bounds["additional"],2)
        self.assertEqual(bounds["direct_missed"],2)
        self.assertEqual(bounds["unreached"],0)
        self.assertEqual(bounds["unrelated"],0)


if __name__=="__main__":
    unittest.main()
