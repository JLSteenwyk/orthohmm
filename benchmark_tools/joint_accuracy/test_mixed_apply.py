import unittest

import numpy as np
from scipy.special import expit

import mixed_apply as app
import mixed_lock as lock
from test_proposals import design


def constant(z):
    return dict(intercept=np.array([z]),sizes=np.array([1]),feature_idx=np.array([0]),
         num_threshold=np.array([0.]),left=np.array([0]),right=np.array([0]),
         is_leaf=np.array([1]),value=np.array([0.]))


class Apply(unittest.TestCase):
    def test_lock(self):
        self.assertIn("mixed_lock.py",lock.driver())
        self.assertIn("mixed_apply.py",app.driver())
        with self.assertRaises(ValueError):
            lock.methods(None)
        for mode in ("seq","phy"):
            for r in app.risk.policies(mode).values():
                if not r["eligible"]:
                    with self.assertRaises(ValueError):
                        lock.methods(r)
                    continue
                schema = lock.structure(r)
                self.assertEqual(schema["train"],list(lock.cases.D+lock.cases.U))
                self.assertEqual(len(schema["widths"]),1+(r["method"]=="agreement"))
                self.assertEqual(schema["target"],"founder" if mode=="seq" else "ortholog")
                self.assertEqual(len(schema["fields"]),max(schema["widths"].values()))
                with self.assertRaises(ValueError):
                    lock.structure(dict(r,guard=.55))

    def test_projection(self):
        for guide in [(),([0,2,4],[1,3,5])]:
            d = design([0,1,2,3],[0,0,1,1],*guide)
            d.z = np.zeros((len(d.called),len(app.contrast.dense.FIELDS[d.mode])),np.float32)
            values = dict(profile=-5.,mixed=5.)
            for method in app.risk.METHODS:
                record = app.risk.policies(d.mode)[method+"_symmetric_g90"]
                fields = lock.structure(record)["fields"]
                models = {k:constant(values[k]) for k in lock.methods(record)}
                data,info = app.evaluate(d,(record,models,fields))
                expected = d.called if method=="agreement" else np.full(len(d.called),method=="mixed")
                calls = np.where(data["events"]==-2,d.called,data["events"]>=0)
                np.testing.assert_array_equal(calls,expected)
                self.assertEqual(info["edits"],int(method!="agreement"))
                np.testing.assert_array_equal(data["probability"],expit(np.where(expected,5.,-5.)))
                for invalid in [(record,models,fields[:-1]),(record,{},fields)]:
                    with self.assertRaises(ValueError):
                        app.evaluate(d,invalid)
