from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

import exterior_panels as study
from exterior_panels import paired_series as series, replay, transfer
from test_scope_examples import miniature
import scope_panels
import lineage_panels


class TestExterior(unittest.TestCase):
    def test_separation(self):
        self.assertIn("exterior_panels.py",series.driver(study))
        seeds = [plan.specification(k)["seed"] for plan in (study,scope_panels,lineage_panels)
                 for k in sum(plan.KEYS.values(),())]
        self.assertEqual(len(set(seeds)),60)
        for k in ("F8","L0","D0","G4","I00","Z0","Y1","F",""):
            with self.assertRaises(ValueError):
                study.specification(k)
        with TemporaryDirectory() as td,patch.object(series,"HERE",Path(td)):
            for stage in study.KEYS:
                with self.assertRaises(ValueError):
                    series.authorize(study,stage)
            with self.assertRaisesRegex(ValueError,"Seq only"):
                study.load(Path(td),"phy")
        self.assertEqual([study.specification(k)["taxa"] for k in study.KEYS["G"]],[21,21,28,28])
        self.assertEqual([study.specification(k)["rate"] for k in study.KEYS["F"]],[.43,1.05]*4)

    def test_prediction(self):
        d,blocks,alt,p = miniature()
        plan = transfer.previous.project.policies("seq")["mean_combined_20_plain"]
        frozen = plan,dict(profile={},combined={}),replay.ex.lock.schema(plan)["fields"]
        for name in ("95_plain_union","any_veto_mixed"):
            spec = replay.rule.policies()[name]
            with patch.object(transfer.logic.numeric,"score",side_effect=[p,p]):
                result,proba,stats = replay.intervention(d,blocks,d.z,(spec,frozen))
            np.testing.assert_array_equal(result.group,alt.group)
            np.testing.assert_array_equal(proba,p)
            self.assertEqual(stats["mixed"],1)
            self.assertEqual(stats["edits"],1)
            for invalid in (dict(spec,cut=.1),replay.rule.policies(True)["ignore_"+name]):
                with self.assertRaisesRegex(ValueError,"Unsupported exterior test"):
                    replay.intervention(d,blocks,d.z,(invalid,frozen))
