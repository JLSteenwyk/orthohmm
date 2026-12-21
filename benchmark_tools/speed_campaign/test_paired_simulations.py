import csv
from pathlib import Path
import unittest

from paired_simulations import CONDITIONS, summarize


def completed(tp=200, label="hash"):
    fraction = tp/200
    return dict(status="complete", checks=dict(scientific_files=label), score=dict(
        tp=tp, fp=200-tp, fn=200-tp, f1=fraction, precision=fraction, recall=fraction))


def failed():
    return dict(status="no_connected_markers", reason="no connected markers")


class PairedTests(unittest.TestCase):
    def setUp(self):
        self.rows = [dict(seed=s, condition=c, status="ready",
            arms={arm: completed() for arm in ("base-seq", "base-phy", "new-seq", "new-phy")})
            for s in (1,2) for c in CONDITIONS]

    def report(self, exact=False):
        return summarize(self.rows, [1,2], exact_phy=exact)

    def test_distinct_denominators_and_failure_direction(self):
        arms = self.rows[0]["arms"]
        arms["new-phy"] = failed()
        self.assertEqual(self.report()["phy"]["gate"], "reject")
        arms["base-phy"] = failed()
        report = self.report()
        self.assertEqual(report["phy"]["stats"]["overall"]["n"], 13)
        self.assertTrue(report["phy"]["conditional"])
        self.assertEqual(report["seq"]["stats"]["overall"]["n"], 14)
        self.assertFalse(report["seq"]["conditional"])
        arms["new-phy"] = completed()
        self.assertEqual(self.report()["phy"]["gate"], "review")
        arms["new-seq"] = failed()
        with self.assertRaisesRegex(ValueError, "Unexpected failure"):
            self.report()

    def test_margin_and_exact_checks(self):
        for row in self.rows:
            row["arms"]["new-phy"] = completed(199)
        self.assertEqual(self.report()["phy"]["gate"], "within_margin")
        self.rows[0]["arms"]["new-phy"] = completed(198)
        self.assertEqual(self.report()["phy"]["gate"], "reject")
        with self.assertRaisesRegex(ValueError, "Exact optimization"):
            self.report(True)
        self.rows[0]["arms"]["new-seq"] = completed(label="different")
        with self.assertRaisesRegex(ValueError, "Exact optimization"):
            self.report()

    def test_condition_review_and_invalid_data(self):
        self.rows[1]["arms"]["new-phy"] = completed(197)
        self.assertEqual(self.report()["phy"]["gate"], "review")
        self.assertIn("divergent", self.report()["phy"]["review"])
        self.rows[1]["arms"]["new-phy"]["score"]["precision"] = .5
        with self.assertRaisesRegex(ValueError, "differs"):
            self.report()
        self.rows[1]["arms"]["new-phy"]["score"]["fn"] += 1
        with self.assertRaisesRegex(ValueError, "reference"):
            self.report()
        self.rows[1] = self.rows[0]
        with self.assertRaisesRegex(ValueError, "duplicate"):
            self.report()

    def test_verified_projection_only(self):
        self.rows[-1].update(status="inapplicable", reason="too few taxa", arms={})
        self.assertEqual(self.report()["seq"]["stats"]["overall"]["n"], 13)
        self.rows[0].update(status="inapplicable", reason="invalid", arms={})
        with self.assertRaisesRegex(ValueError, "projection"):
            self.report()

    def test_development_readback(self):
        # The Seq table stores one receipt per verified identical pair.
        cases = {}
        for filename in ("sequence_development.tsv", "dev_spol.tsv"):
            with Path(__file__).with_name(filename).open() as stream:
                for row in csv.DictReader(stream, delimiter="\t"):
                    key = row["condition"], int(row["seed"])
                    record = cases.setdefault(key, dict(condition=key[0], seed=key[1], status="ready", arms={}))
                    if row.get("status") == "no_connected_markers":
                        entry = failed()
                    else:
                        values = {k:int(row[k]) for k in ("tp", "fp", "fn")}
                        values.update({k:float(row[k]) for k in ("f1", "precision", "recall")})
                        entry = dict(status="complete", score=values,
                                     checks=dict(scientific_files=row["scientific_files"]))
                    for arm in {None:("base-seq", "new-seq"), "exact":("base-phy",),
                                "retree_two":("new-phy",)}.get(row.get("arm"), ()):
                        self.assertNotIn(arm, record["arms"])
                        record["arms"][arm] = entry
        result = summarize(list(cases.values()), range(20261101,20261111), exact_phy=False)
        self.assertEqual(result["seq"]["stats"]["overall"]["n"], 70)
        self.assertEqual(result["phy"]["stats"]["overall"]["n"], 67)
        self.assertEqual(result["phy"]["gate"], "within_margin")
        self.assertAlmostEqual(result["phy"]["stats"]["overall"]["delta"]["f1"], .0001614, places=7)
