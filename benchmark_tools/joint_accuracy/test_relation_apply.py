import unittest
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

import relation_replay as replay
from relation_replay import app,lock,project


class Decision(unittest.TestCase):
    def test_schema(self):
        self.assertIn("relation_replay.py",replay.driver())
        for mode in ("seq","phy"):
            for plan in project.policies(mode).values():
                if plan["method"]=="profile":
                    continue
                k = app.method(plan)
                s = lock.schema(plan)
                self.assertEqual(s["stage"],k)
                self.assertEqual(len(s["fields"]),app.rel.SETS[mode][k])
                self.assertEqual(tuple(s["train"]),replay.cases.KEYS)
                with self.assertRaises(ValueError):
                    app.method(dict(plan,r=.51))
        for invalid in (None,{},project.control("phy")):
            with self.assertRaises(ValueError):
                app.method(invalid)

    def test_deployment_scores(self):
        d = SimpleNamespace(mode="seq",sp=np.arange(3),called=np.ones(3,bool),
              tasks=replay.cases.ancestry.Interactions(*np.triu_indices(3,1)),guide=(),
              group=np.zeros(3,int))
        x,y = d.tasks
        blocks = [app.assignment.Block(d.sp,np.arange(3),x,y)]
        plan = project.policies("seq")["mean_combined_20_plain"]
        z = np.zeros((3,len(app.rel.profile.dense.FIELDS["seq"])),np.float32)
        data = plan,dict(profile="first",combined="second"),lock.schema(plan)["fields"]
        with patch.object(app.logic.numeric,"score",side_effect=[np.full(3,.1),np.array([.6,.2,0.])]):
            alt,p = app.intervention(d,blocks,z,data)
        np.testing.assert_allclose(p,[.35,.15,.05])
        self.assertEqual(alt.replacements,1)
        with self.assertRaises(ValueError):
            app.intervention(d,blocks,z,(plan,{},data[2]))
