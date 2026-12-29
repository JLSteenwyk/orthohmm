from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import empirical_forecast as forecast

reg = forecast.registry


class Authorization(unittest.TestCase):
    def test_closed(self):
        with TemporaryDirectory() as temp,patch.object(reg,"HERE",Path(temp)):
            with self.assertRaisesRegex(ValueError,"closed"):
                reg.authorize()

    def test_rejected(self):
        confirmation = dict(stage="H",decisions=[dict(mode="seq",status="review"),
                dict(mode="phy",status="reject")])
        permit = dict(stage="E",training="D+U",readback="J027-review",digest="bound",
                      approved=["seq"],review="Assessed all registered criteria.")
        self.assertEqual(reg.approve(permit,confirmation,"bound",["seq","phy"]),("seq",))
        for change in [dict(stage="H"),dict(training="D"),dict(readback="J026-review"),
                       dict(digest="other"),dict(approved=["phy"]),dict(approved=[]),
                       dict(review="  "),dict(approved=["seq","seq"])]:
            with self.assertRaises(ValueError):
                reg.approve(dict(permit,**change),confirmation,"bound",["phy","seq"])
        with self.assertRaises(ValueError):
            reg.approve(permit,confirmation,"bound",["phy"])

    def test_complete(self):
        cases = ("seq","phy")
        roll = {forecast.name(ds,m):forecast.name(ds,m) for ds,m in product(reg.ORDER,cases)}
        self.assertEqual(len(roll),8)
        self.assertIn("empirical_forecast.py",forecast.driver())
        self.assertIn("edit_products.py",forecast.driver())
        for suffix in ("","-attempt2","-attempt10"):
            roll["J032-ob-seq"] = "J032-ob-seq"+suffix
            forecast.expected(cases,roll)
        for value in ["J032-qfo-seq","J032-ob-seq-attempt1","J032-ob-seq/other",""]:
            roll["J032-ob-seq"] = value
            with self.assertRaises(ValueError):
                forecast.expected(cases,roll)
        del roll["J032-ob-seq"]
        with self.assertRaises(ValueError):
            forecast.expected(cases,roll)
