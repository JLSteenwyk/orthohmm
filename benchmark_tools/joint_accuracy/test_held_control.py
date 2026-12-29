from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch
import numpy as np

import held_control as h


class HeldTests(unittest.TestCase):
    def test_permission(self):
        seal = dict(decisions=[dict(mode="phy",status="reject"),dict(mode="seq",status="review")])
        manifest = dict(stage="V",training="D",readback="J017-stress",readback_sha256="example",
                        review="numerical and stratum review",approved=["seq"])
        self.assertEqual(h.permission("V",seal,manifest,"example"),("seq",))
        for k,v in (("approved",["phy"]),("stage","H"),("training","U"),("approved",["seq","seq"]),
                    ("review",""),("approved",[]),("readback_sha256","other")):
            with self.assertRaises(ValueError):
                h.permission("V",seal,dict(manifest,**{k:v}),"example")
        with TemporaryDirectory() as td,patch.object(h,"HERE",Path(td)):
            for name in h.TITLES:
                with self.assertRaisesRegex(ValueError,"Panel closed"):
                    h.authorize(name)

    def test_replay_artificial(self):
        kinds = ("marker",)*8+("mixed","ancient")
        for model in ("lg","jtt"):
            spec = dict(key="unit",taxa=8,seed=97024,model=model,rate=.7,clustered=True)
            with TemporaryDirectory() as tmp:
                old = np.random.get_state()
                data = h.reproducible(Path(tmp)/"panel",spec,kinds)
                new = np.random.get_state()
                self.assertEqual(old[2:],new[2:])
                np.testing.assert_array_equal(old[1],new[1])
                self.assertEqual([r["condition"] for r in data],list(h.jr.panel.VIEWS))
                self.assertEqual(len(data),4)
