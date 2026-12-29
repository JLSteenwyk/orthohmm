import unittest
from types import SimpleNamespace

import numpy as np
from test_ancestry_truth import constructed
import bounded_projection as b


class Bounded(unittest.TestCase):
    def test_batches(self):
        ids = np.arange(17)//4
        part = b.scopes.Scopes(ids,ids,np.ones(5,bool),np.array([True,True,True,True,False]),0,0)
        sp = np.arange(17)%3
        for limit,n in ((1,4),(4,4),(10,2),(20,1)):
            groups = list(b.batches(part,sp,limit))
            self.assertEqual(len(groups),n)
            pair = [b.geometry(sets,sp)[1] for sets in groups]
            whole = part.pairs(sp)
            for k in ("x","y"):
                np.testing.assert_array_equal(np.concatenate([getattr(v,k) for v in pair]),getattr(whole,k))
        with self.assertRaises(ValueError):
            list(b.batches(part,sp,0))

    def test_per_block(self):
        for mode in ("seq","phy"):
            d = constructed(mode).design
            if mode=="phy":
                d.guide = np.array([0]+list(range(9,16))),np.arange(1,9)
            obs = SimpleNamespace(graph=SimpleNamespace(species=d.sp),group=d.group)
            choice = dict(mode=mode,t=.5,b=.15)
            blocks,pairs = b.geometry([np.arange(9)],d.sp)
            p = (pairs.x//2==pairs.y//2).astype(float)
            result = b.intervention(obs,mode,blocks,pairs,d.called,d.guide,p,choice)
            target = b.assignment.propose(d,b.assignment.prepare(d,"linked"),p,.5,.15)
            np.testing.assert_array_equal(result.group,target.group)
            np.testing.assert_array_equal(result.events,target.events)
