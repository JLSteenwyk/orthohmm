from pathlib import Path
import unittest

import development_diagnostics as diag


def data(key):
    return list(diag.tab(Path(__file__).with_name("D_"+key+".tsv")))


class RegisteredOutputs(unittest.TestCase):
    def test_d_reports(self):
        controls = data("controls")
        self.assertEqual(len(controls),56)
        for mode in diag.sel.MODES:
            breakdown = [r for r in data("access") if r["mode"]==mode]
            events = [r for r in data("events") if r["mode"]==mode]
            def ctrl(arm,scope="observed"):
                record, = [r for r in controls if r["mode"]==mode and r["scope"]==scope
                           and r["arm"]==arm and r["by"]=="all"]
                self.assertEqual(int(record["histories"]),8)
                self.assertEqual(int(record["observations"]),32)
                return record
            base = ctrl("R138")
            diag.sel.exact(base,diag.sums(breakdown,"fp fn"))
            diag.sel.exact(base,diag.sums(events,"tp fp fn"))
            for r in breakdown:
                self.assertEqual(int(r["fn"]),int(r["linked_add"])+int(r["outside"]))
                self.assertEqual(int(r["outside"]),int(r["new_reach"])+int(r["still_outside"]))
                self.assertEqual(int(r["fn"]),sum(int(r[k]) for k in
                    ("significant","prefilter","scored_weak","unseen_weak")))
            for item in data("recovery"):
                if item["mode"]==mode:
                    s,k = item["scope"],item["metric"]
                    delta = float(ctrl("R138",s)[k])-float(ctrl("control",s)[k])
                    self.assertAlmostEqual(delta,float(item["delta"]),places=14)
                    self.assertLessEqual(float(item["lower"]),delta)
                    self.assertGreaterEqual(float(item["upper"]),delta)

    def test_detection(self):
        signals = data("detection")
        self.assertEqual({r["view"] for r in signals if r["correlation"]=="NA"},{"intact","loss"})
        self.assertEqual(len(signals),4)
