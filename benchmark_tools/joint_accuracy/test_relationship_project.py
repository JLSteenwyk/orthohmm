import unittest
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

import ancestry_check as independent
import relationship_project as p


class Project(unittest.TestCase):
    def test_plan(self):
        self.assertIn("membership_moves.py",p.driver())
        for mode,number in (("seq",25),("phy",12)):
            plans = p.policies(mode)
            self.assertEqual(len(plans),number)
            self.assertNotIn(p.CONTROL,plans)
            self.assertEqual(sum(r["move"] for r in plans.values()),13 if mode=="seq" else 0)
            self.assertEqual({(r["r"],r["a"]) for r in plans.values()},set(p.RATES))
            self.assertEqual(sum(r["method"]=="profile" for r in plans.values()),int(mode=="seq"))
        with self.assertRaises(ValueError):
            p.policies("both")

    def test_method(self):
        scores = dict(profile=np.array([.4,.7]),combined=np.array([.6,.9]))
        np.testing.assert_allclose(p.method_scores(scores,"mean_combined",2),[.5,.8])
        self.assertIs(p.method_scores(scores,"combined",2),scores["combined"])
        for name in ("mean_mixed","bogus"):
            with self.assertRaises(ValueError):
                p.method_scores(scores,name,2)
        with self.assertRaises(ValueError):
            p.method_scores(scores,"profile",3)
        scores["profile"][1] = np.nan
        with self.assertRaises(ValueError):
            p.method_scores(scores,"mean_combined",2)

    def test_complete_grid(self):
        rng = np.random.default_rng(31)
        species = np.array([0,1,1,2,2,3])
        x,y = np.nonzero(np.triu(species[:,None]!=species[None,:],1))
        tasks = p.cases.ancestry.Interactions(x,y)
        group = np.array([2,1,2,2,1,1])
        for mode in ("seq","phy"):
            blocks = [p.assignment.Block(np.arange(len(group)),np.arange(len(x)),x,y)]
            d = SimpleNamespace(mode=mode,key="D9",view="test",group=group,sp=species,
                tasks=tasks,called=group[x]==group[y],guide=(np.array([0,2,4]),np.array([1,3,5])))
            scores = {m:rng.random(len(x)) for m in ("relational","combined","profile")}
            with patch.object(p.assignment,"prepare",return_value=blocks):
                rows = list(p.grid(d,scores))
            self.assertEqual([r["policy"] for r,_ in rows],list(p.plans(mode)))
            for r,t in rows:
                edits = independent.verify(d,blocks,t.group,t.events)
                self.assertEqual(edits,r["replaced"])
                if not r["move"]:
                    self.assertEqual(r["steps_prior"]+r["steps_greedy"],0)
                w = p.assignment.opt.affinity(p.method_scores(scores,r["method"],len(x)),
                                              d.called,r["t"],r["b"])
                self.assertEqual((w[t.called(d.called)].sum()-w[d.called].sum())/1e9,r["gain"])
