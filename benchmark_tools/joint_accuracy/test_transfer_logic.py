from copy import deepcopy
import unittest
import numpy as np

import transfer_predict as t
from test_ancestry_truth import constructed
from test_effects import example


class Transfer(unittest.TestCase):
    def test_apply(self):
        for mode in t.REG.MODES:
            obs = constructed(mode)
            d = obs.design
            if mode=="phy":
                d.guide = np.array([0]+list(range(9,16))),np.arange(1,9)
            t.logic.replay(d,deepcopy(d),len(d.z[0]))
            prior = d.called.copy()
            spec = dict(mode=mode,stage="J015",method="sparse",scope="linked",t=.5,b=0.)
            same,r = t.logic.apply(d,spec,prior.astype(float))
            self.assertEqual(r["edits"],0)
            self.assertFalse(len(same["added"])+len(same["dropped"]))
            with self.assertRaises(ValueError):
                t.logic.apply(d,dict(spec,mode="unknown"),prior)
            code = d.code()
            groups = np.array([0,0,1,1,2,2,3,3,3])
            x,y = d.tasks
            tprob = (groups[x]==groups[y]).astype(float)
            out,stats = t.logic.apply(d,spec,tprob)
            self.assertGreater(stats["edits"],0)
            self.assertEqual(len(out["events"]),len(tprob))
            self.assertEqual(set(out["added"]),set(code[(out["events"]>=0)&~prior]))
            np.testing.assert_array_equal(prior,d.called)
            changed = deepcopy(d)
            changed.called[3] ^= True
            with self.assertRaises(ValueError):
                t.logic.replay(changed,d,1)

    def test_boundaries(self):
        for mode in t.REG.MODES:
            obs,_ = example(mode)
            d = obs.design
            p = np.linspace(0.,1.,len(d.tasks.x))
            d.z = p[:,None]
            t.logic.replay(d,deepcopy(d),1)
            spec = dict(mode=mode,stage="J006",method="direct",cut=.5,join=.9)
            arrays,stats = t.logic.apply(d,spec,p)
            self.assertEqual(len(arrays["group"]),len(d.group))
            self.assertNotIn("dropped",arrays)
            self.assertGreaterEqual(stats["edits"],0)

    def test_provenance(self):
        manifest = t.driver()
        self.assertIn("transfer_logic.py",manifest)
        self.assertIn("ancestry_features.py",manifest)
        self.assertIn("numeric_trees.py",manifest)
        self.assertIn("engine.py",manifest)
