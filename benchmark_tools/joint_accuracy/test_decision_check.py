from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np

import decision_check as task
from decision_check import stream
from test_proposals import design


class Check(unittest.TestCase):
    def test_required(self):
        with TemporaryDirectory() as td, patch.object(task.series,"HERE",Path(td)):
            for name,plan in task.PLANS.items():
                self.assertIn("decision_check.py",task.driver(plan))
                self.assertEqual(name,plan.STUDY)
                with self.assertRaisesRegex(ValueError,"No transfer"):
                    task.settings(Path(td),plan,"seq")

    def test_batch(self):
        app = task.APPS["J054"]
        for guide in ((),([0,2,4],[1,3,5])):
            d = design([0,1,2,3],[0,0,1,1],*guide)
            d.z = np.zeros((len(d.called),len(stream.batch.dense.FIELDS[d.mode])),np.float32)
            plan = app.transfer.previous.project.policies(d.mode)[
                "relational_35_plain" if guide else "mean_combined_20_plain"]
            stage = app.transfer.previous.method(plan)
            fixed = plan,{"profile":{},stage:{}},task.ex.lock.schema(plan)["fields"]
            trial = app.rules.policies(d.mode)["P_R"],fixed
            bank = SimpleNamespace(complete=lambda:None) if guide else None
            state = SimpleNamespace(g=d.group,sp=d.sp,mode=d.mode,part=d.scopes,
                                     nominations=0,completion=0,bank=bank,tree=d.guide)
            p = np.full(len(d.called),.95)
            blocks = stream.batch.assignment.prepare(d,"linked")
            with patch.object(app.transfer.logic.numeric,"score",return_value=p):
                with patch.object(stream.stream,"evidence",return_value=(d,blocks,d.z)):
                    snapshot,cost = stream.predict(state,trial,app.intervention,2,d)
                expected,info = app.evaluate(d,trial)
                stream.audit.identical(snapshot,expected)
                self.assertEqual(cost["batches"],1)
                self.assertEqual(cost["edits"],1)
                for key,val in info.items():
                    self.assertEqual(cost[key],val)
                with patch.object(stream.stream,"evidence",return_value=(d,blocks,d.z+.1)):
                    with self.assertRaisesRegex(ValueError,"Batch features"):
                        stream.predict(state,trial,app.intervention,2,d)

    def test_zero(self):
        d = design([0,1],[0,0])
        d.scopes.wide_ok[:] = False
        state = SimpleNamespace(g=d.group,sp=d.sp,mode="seq",part=d.scopes,
                                nominations=0,completion=0,bank=None,tree=())
        data,report = stream.predict(state,(dict(mode="seq"),),None)
        np.testing.assert_array_equal(data["group"],d.group)
        self.assertEqual(report["edits"],0)
        self.assertFalse(len(data["events"]))
        with self.assertRaises(ValueError):
            stream.predict(state,(dict(mode="phy"),),None)
