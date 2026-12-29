import unittest
import numpy as np

import mixed_calibration as study


class HeldTests(unittest.TestCase):
    def test_change(self):
        self.assertIn("mixed_calibration.py",study.driver())
        y = np.array([1,0,1],bool)
        p = dict(original=np.array([.1,.2,.3]),mixed=np.full(3,.5),profile=y.astype(float))
        r = study.contrast(y,p,y)
        self.assertAlmostEqual(r["bias_original"],-.8)
        self.assertAlmostEqual(r["d_brier_profile"],-.25)
        with self.assertRaises(ValueError):
            study.contrast(y,dict(p,mixed=np.zeros(1)),y)

    def test_held(self):
        keys = study.cases.U
        rows = [dict(panel="U",key=k,view="stress",mode="phy",prior="all",n=500 if i else 5000,
                   positive=3,d_brier_profile=.1 if i else -.1) for i,k in enumerate(keys)]
        a = study.summarize(rows,keys)
        self.assertEqual(a["d_brier_profile_better"],1)
        self.assertAlmostEqual(a["d_brier_profile"],.075)
        self.assertEqual(a["n"],8500)
        for run in (rows[:-1],rows+rows):
            with self.assertRaises(ValueError):
                study.summarize(run,keys)
