import unittest

from summarize_protected import CONDITIONS, summarize


def outcome(tp):
    return dict(status="complete", checks=dict(scientific_files="ok"), score=dict(
        tp=tp, fp=0, fn=100-tp, precision=1, recall=tp/100, f1=2*tp/(100+tp)))


def cases():
    return [dict(index=i, condition=c, case=f"{c}_1", result=outcome(99),
                 controls=dict(exact=outcome(99), retree_two=outcome(98)))
            for i,c in enumerate(CONDITIONS)]


class DevelopmentResults(unittest.TestCase):
    def test_guardrail_compares_to_auto_not_retree(self):
        rows = cases()
        rows[0]["result"] = outcome(97)
        result = summarize(rows, [1], False)
        self.assertEqual(result["f1_guardrail"], "within_margin")
        self.assertIn("recall", result["review"][rows[0]["condition"]])
        self.assertEqual(result["stats"]["overall"]["directions"]["f1"]["worse"], 1)
        rows[0]["result"] = outcome(80)
        self.assertEqual(summarize(rows, [1], False)["f1_guardrail"], "reject")
        self.assertNotIn("f1_guardrail", summarize(rows, [1], True))

    def test_missing_marker_not_imputed_or_dropped(self):
        rows = cases()
        failure = dict(status="no_connected_markers", reason="missing")
        rows[0]["result"] = failure
        with self.assertRaises(ValueError):
            summarize(rows, [1], False)
        rows[0]["controls"] = dict(exact=failure, retree_two=failure)
        report = summarize(rows, [1], False)
        self.assertEqual(report["f1_guardrail"], "incomplete")
        self.assertEqual(report["joint_marker_failures"], [rows[0]["case"]])
        self.assertEqual(report["stats"]["overall"]["n"], len(rows)-1)

    def test_missing_or_duplicate(self):
        rows = cases()
        for bad in (rows[1:], rows[1:] + [rows[-1]]):
            with self.assertRaises(ValueError):
                summarize(bad, [1], False)
