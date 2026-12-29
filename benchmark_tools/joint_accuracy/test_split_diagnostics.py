import unittest
import numpy as np

import split_study as study


class Diagnostics(unittest.TestCase):
    def example(self, gap=.80, hit=.5):
        sp = np.array([0,1,0,1,2])
        daughter = np.array([0,0,1,1,1])
        peak = np.array([[0,.8,0,.5,.7],[.8,0,hit,0,.6],[0,hit,0,.7,.7],
                         [.5,0,.7,0,.65],[.7,.6,.7,.65,0]])
        bg = np.array([[0,.5,gap],[.5,0,gap],[gap,gap,0]])[np.ix_(sp,sp)]
        result, = study.traits.signals(sp,daughter,peak,bg)
        return result

    def test_distance(self):
        self.assertIn("split_diagnostics.py", study.driver())
        r = self.example()
        self.assertEqual(r["span"],.625)
        self.assertIsNone(r["far_margin"])
        self.assertEqual(r["bridge"],0.)
        self.assertEqual(r["outside"],1)
        self.assertAlmostEqual(r["shared_margin"],.2)
        self.assertGreater(r["shared_excess"],0.)
        alt = self.example(.3)
        self.assertEqual(alt["span"],1.)
        self.assertEqual(alt["outside"],0)
        self.assertIsNone(alt["bridge"])
        self.assertEqual(alt["far_margin"],alt["shared_margin"])
        self.assertEqual(alt["far_excess"],alt["shared_excess"])

    def test_missing(self):
        a = self.example(.3, -1.)
        for k in ("shared_margin","shared_excess","far_margin","far_excess"):
            self.assertIsNone(a[k])
        sp = np.array([0,1,0,1])
        bg = (sp[:,None]!=sp[None,:]) * -1.
        r, = study.traits.signals(sp,np.array([0,0,1,1]),-bg,bg)
        self.assertIsNone(r["span"])
        self.assertIsNone(r["shared_margin"])
        self.assertFalse(r["background"])
        with self.assertRaises(ValueError):
            list(study.traits.signals(sp,np.array([0,1,1,1]),-bg,bg))

    def test_counts(self):
        row = dict(self.example(), **dict.fromkeys(study.OUTCOMES,0), mode="seq", panel="D",
                   down=3,up=0,retained=1,agree=1)
        row.update(edits=1,removed_fp=20)
        trouble = dict(row,harmful=1,lost_tp=9)
        view = study.group([row,trouble])
        self.assertEqual({r["level"] for r in view if r["by"]=="supported"}, set("RHW"))
        self.assertEqual(next(r["lost_tp"] for r in view if r["by"]=="eligible_split"),9)
        self.assertEqual(len(list(study.distributions([row,trouble]))),2*len(study.EVIDENCE))
