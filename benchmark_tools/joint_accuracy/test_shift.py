import unittest
import numpy as np
import shift_extract as replay


class ReplayTests(unittest.TestCase):
    def test_identical(self):
        a = dict(p=np.array([.5]))
        replay.same(a,dict(p=a["p"].copy()))
        for b in ({},dict(p=np.array([.5],np.float32)),dict(p=np.array([np.nextafter(.5,1)])),
                  dict(p=a["p"],added=np.empty(0))):
            with self.assertRaises(ValueError):
                replay.same(a,b)

    def test_sources(self):
        from pathlib import Path
        for k in replay.study.KEYS:
            inputs = replay.paths(Path("."),k)
            self.assertEqual(len(set(inputs)),6)
            self.assertTrue(all(not p.name.startswith(("J018","J019")) for p in inputs))
