from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

import lineage_panels as plan
from lineage_panels import replay, transfer, paired_series as series
import scope_panels as older
from test_scope_examples import miniature


class Transfer(unittest.TestCase):
    def test_release(self):
        with TemporaryDirectory() as td, patch.object(series, "HERE", Path(td)):
            for stage in plan.KEYS:
                with self.assertRaisesRegex(ValueError, "No transfer approved"):
                    series.authorize(plan,stage)
        self.assertIn("lineage_panels.py", series.driver(plan))
        def seeds(protocol):
            return {protocol.specification(k)["seed"] for k in sum(protocol.KEYS.values(),())}
        self.assertEqual(len(seeds(older) | seeds(plan)), 40)
        self.assertEqual([plan.specification(k)["model"] for k in plan.KEYS["L"]], ["pmb","pmb","lg","lg"]*2)
        self.assertEqual([series.preceding(plan,k) for k in plan.KEYS], [None,"L","M"])
        for k in ("L8","X4","M5","N8","M01","T0","U3",""):
            with self.assertRaises(ValueError):
                plan.specification(k)

    def test_equivalent_thresholds(self):
        for stage, prior in zip(plan.KEYS,older.KEYS,strict=True):
            def vote(protocol, panel, key, x):
                views = ("stress",) if panel in ("L","X") else series.gates.VIEWS
                fields = ("d_gene_p","d_gene_r","founder_d_precision","other_d_precision")
                fixed = dict.fromkeys(fields, .01)
                if key in fixed:
                    fixed[key] = x
                rows = []
                for i,k in enumerate(protocol.KEYS[panel]):
                    row = dict(key=k, scale=protocol.specification(k)["rate"], d_precision=.01,d_recall=.01, **fixed)
                    if key not in fixed and i%2:
                        row[key] = x
                    rows.extend(dict(row, view=v) for v in views)
                result = dict(**fixed, status="review", reasons="none")
                with self.assertRaises(ValueError):
                    protocol.additional(panel,rows[1:],result.copy())
                protocol.additional(panel,rows,result)
                return result
            for k in ("d_gene_p","d_gene_r","founder_d_precision","other_d_precision","d_precision","d_recall"):
                for x in (-.2,-1e-13,0.,.2):
                    result = vote(plan,stage,k,x)
                    self.assertEqual(result, vote(older,prior,k,x))
                    self.assertEqual(result["status"] == "reject", x<0.)

    def test_deployed(self):
        d, blocks, _, p = miniature()
        upstream = transfer.previous.project.policies("seq")["mean_combined_20_plain"]
        source = upstream, dict(profile={},combined={}), replay.ex.lock.schema(upstream)["fields"]
        choice = replay.rules.policies("seq")["P_R"]
        for vals,expected in ((p,0), (np.full(len(p),.95),1)):
            with patch.object(transfer.logic.numeric, "score", side_effect=[vals,vals]):
                result,raw,info = replay.intervention(d,blocks,d.z,(choice,source))
            self.assertEqual(info["joins"],expected)
            self.assertEqual(info["edits"],expected)
            self.assertEqual(info["splits"],0)
            np.testing.assert_array_equal(raw,vals)
            if expected:
                self.assertTrue(result.called(d.called).all())
            else:
                np.testing.assert_array_equal(result.called(d.called), d.called)
        with self.assertRaises(ValueError):
            replay.intervention(d,blocks,d.z,(dict(choice,mode="phy"),source))
