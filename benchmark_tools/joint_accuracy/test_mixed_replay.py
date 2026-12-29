import unittest

import numpy as np

import mixed_replay as r
from test_proposals import design


class Replay(unittest.TestCase):
    def test_corruption(self):
        self.assertIn("mixed_replay.py",r.driver())
        d = design([0,1,2],[0,0,1])
        p = np.array([.01,.98,.03])
        g = np.array([3,4,3])
        e = np.array([-1,0,-1])
        arrays = dict(probability=p,group=g,events=e,added=np.array([2]),dropped=np.array([1]))
        r.same(d,arrays,(g,e),p)
        for k,v in arrays.items():
            with self.assertRaises(ValueError):
                r.same(d,dict(arrays,**{k:v+.01}),(g,e),p)
