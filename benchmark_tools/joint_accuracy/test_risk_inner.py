from pathlib import Path
from unittest.mock import patch
import unittest

import risk_inner as r


class Inner(unittest.TestCase):
    def test_triple_exclusions(self):
        self.assertIn("risk_inner.py",r.driver())
        for i in range(4):
            recipe = r.settings(Path("."),"J042",i,"phy")
            self.assertEqual(len(recipe["train"]),4)
            self.assertEqual(len(recipe["held"]),12)
            self.assertFalse(set(recipe["train"])&set(recipe["held"]))
        for i in range(6):
            train,held = r.nest.partition(i)
            index = r.route(i)
            self.assertEqual(set(index),set(train))
            self.assertEqual(len(set(index.values())),2)
            for k,m in index.items():
                seen,pred = r.single(m)
                self.assertNotIn(k,seen)
                self.assertIn(k,pred)
                self.assertFalse(set(seen)&set(held))
                self.assertEqual(len(seen),4)
            self.assertEqual(len(r.paths(Path("."),"J043",i,"seq")),22)

    def test_selection(self):
        for mode,key in (("seq","mean_combined_20_plain"),("phy","relational_35_plain")):
            plan = r.selected.project.policies(mode)[key]
            with patch.object(r.lock,"decision",return_value=plan):
                spec = r.settings(None,"J043",4,mode)
            self.assertEqual(spec["method"],plan["method"].removeprefix("mean_"))
            self.assertEqual(len(spec["train"]),8)
            self.assertEqual(len(spec["held"]),8)
        with self.assertRaises(ValueError):
            r.settings(None,"J042",4,"seq")
        with self.assertRaises(ValueError):
            r.settings(None,"J043",6,"seq")
        with self.assertRaises(ValueError):
            r.settings(None,"J039",1,"seq")
        bad = r.single(0)
        with patch.object(r,"single",return_value=bad):
            with self.assertRaisesRegex(ValueError,"history"):
                r.route(0)
