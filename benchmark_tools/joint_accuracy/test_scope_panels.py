from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

import scope_panels as plan
from scope_panels import lock,paired_series as series
from scope_lock import app
from test_scope_examples import miniature


class Deployment(unittest.TestCase):
    def test_no_exposure(self):
        with TemporaryDirectory() as td,patch.object(series,"HERE",Path(td)):
            for stage in plan.KEYS:
                with self.assertRaisesRegex(ValueError,"No transfer approved"):
                    series.authorize(plan,stage)
        self.assertIn("scope_lock.py",series.driver(plan))
        designs = [plan.specification(k) for k in sum(plan.KEYS.values(),())]
        self.assertEqual(len({k["seed"] for k in designs}),20)
        self.assertEqual([series.preceding(plan,k) for k in plan.KEYS],[None,"X","Y"])
        self.assertEqual([plan.specification(k)["rate"] for k in plan.KEYS["X"]],[.46,1.04]*4)
        for key in ("D0","U0","T0","H7","V0","W1","B0","C3","X8","X01","Y4"):
            with self.assertRaises(ValueError):
                plan.specification(key)

    def test_no_deterioration(self):
        for panel,keys in plan.KEYS.items():
            fields = ("d_gene_p","d_gene_r","founder_d_precision","other_d_precision")
            fixed = dict.fromkeys(fields,.01)
            views = ("stress",) if panel=="X" else series.gates.VIEWS
            rows = [dict(key=k,scale=plan.specification(k)["rate"],view=v,d_precision=.02,d_recall=.01,**fixed)
                    for k in keys for v in views]
            before = dict(status="review",reasons="none",**fixed)
            out = before.copy()
            plan.additional(panel,rows,out)
            self.assertEqual(out["status"],"review")
            with self.assertRaises(ValueError):
                plan.additional(panel,rows[:-1],out)
            for f in fields:
                changed = [dict(r,**{f:-1e-11}) for r in rows]
                out = dict(before,**{f:-1e-11})
                plan.additional(panel,changed,out)
                self.assertEqual(out["status"],"reject")
            for metric in ("d_precision","d_recall"):
                changed = [dict(r,**{metric:-1e-14}) if r["scale"]==rows[0]["scale"] else r for r in rows]
                out = dict(before,status="reject",reasons="other")
                plan.additional(panel,changed,out)
                self.assertIn("min_rate_"+metric,out["reasons"])
                self.assertIn("other",out["reasons"])

    def test_fitted_paths(self):
        d,blocks,alt,p = miniature()
        primary = app.previous.project.policies("seq")["mean_combined_20_plain"]
        schema = lock.ex.lock.schema(primary)
        source = primary,dict(profile={},combined={}),schema["fields"]
        for name,val,keep in (("sqrt_95_plain",.94,0),("sqrt_95_plain",.95,1),("agree_50",None,1)):
            policy = app.gate.policies("seq")[name]
            config = policy,source,None if val is None else {}
            estimated = [p,p]+([] if val is None else [np.array([val])])
            with patch.object(app.logic.numeric,"score",side_effect=estimated):
                answer,score,info = app.intervention(d,blocks,d.z,config)
            self.assertEqual(info["edits"],keep)
            np.testing.assert_array_equal(score,p)
            np.testing.assert_array_equal(answer.group,alt.group if keep else d.group)
        with self.assertRaises(ValueError):
            app.intervention(d,blocks,d.z,(policy,source,{}))
