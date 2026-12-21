import copy
import csv
import io
import unittest

from simulation_audit import case_table, summarize, verify_receipt
from simulation_screen import ARMS, CONDITIONS, FAILURE, check_arms, failure


def rows():
    checks = {name: name for name in ("phylogeny_candidate_superfamilies.txt",
                                      "phylogeny_candidate_merges.json", "orthohmm_edges.txt")}
    return [dict(index=i, condition=condition, archived_status="complete",
                 arms={k: dict(status="complete", checks=checks.copy(),
                               score=dict(precision=.8, recall=.8, f1=.8)) for k in ARMS})
            for i, condition in enumerate(CONDITIONS)]


class SimulationChecks(unittest.TestCase):
    def test_case_table_separates_failure_and_alignment_counts(self):
        good, bad = rows()[:2]
        good.update(seed=5, alignments=dict(families=8, mafft_gapped=2, changed=1))
        for arm in good["arms"].values():
            arm["score"].update(tp=4, fp=1, fn=1)
            arm["checks"]["scientific_files"] = "digest"
        bad.update(seed=5, arms={k: dict(status="no_connected_markers") for k in ARMS})
        f = io.StringIO()
        case_table([bad, good], f)
        records = list(csv.DictReader(f.getvalue().splitlines(), delimiter="\t"))
        self.assertEqual(len(records), 6)
        self.assertEqual([r["arm"] for r in records if r["changed"]], ["famsa"])
        self.assertEqual([r["tp"] for r in records], ["4"] * 3 + [""] * 3)
        self.assertTrue(all(not r["f1"] for r in records[3:]))

    def test_legacy_inventory_only_when_requested(self):
        old = dict(partition="a")
        extended = dict(old, file_count=20, scientific_files="b")
        verify_receipt(old, extended, True)
        verify_receipt(extended, extended, False)
        self.assertEqual(old, {"partition": "a"})
        for receipt, legacy in ((old, False), (extended, True), (dict(partition="c"), True),
                                (dict(old, file_count=20), True), (dict(extended, file_count=1), False)):
            with self.assertRaises(ValueError):
                verify_receipt(receipt, extended, legacy)

    def test_error_after_stdout_reordering(self):
        log = f"orthohmm.phylogeny.PhylogenyConfigurationError: {FAILURE} represent these taxa: A\nProgress"
        self.assertEqual(failure(1, log)["status"], "no_connected_markers")
        for code, msg in [(2, log), (1, "unknown"), (1, log+"\nValueError: other")]:
            with self.assertRaises(RuntimeError):
                failure(code, msg)

    def test_unpaired_or_changed_predictions_cannot_pass(self):
        for arm in ARMS:
            case = rows()[0]["arms"]
            case[arm]["checks"]["orthohmm_edges.txt"] = "modified"
            with self.assertRaises(ValueError):
                check_arms(case)
        case = rows()[0]["arms"]
        case["famsa"] = dict(status="no_connected_markers")
        with self.assertRaises(ValueError):
            check_arms(case)

    def test_completeness_and_condition_review(self):
        panel = rows()
        n = len(panel)
        self.assertEqual(summarize(panel[:-1], n)["f1_guardrail"], "pending")
        with self.assertRaises(ValueError):
            summarize(panel+[panel[-1]], n)
        panel[1]["arms"]["famsa"]["score"]["recall"] = .79
        self.assertIn(CONDITIONS[1], summarize(panel, n)["review"])
        for case in panel:
            case["arms"]["famsa"]["score"]["f1"] = .795
        self.assertEqual(summarize(panel, n)["f1_guardrail"], "within_margin")
        panel[1]["arms"]["famsa"]["score"]["f1"] = .79
        self.assertEqual(summarize(panel, n)["f1_guardrail"], "reject")

    def test_failures_are_not_imputed(self):
        panel = rows()
        extra = copy.deepcopy(panel[0])
        extra.update(index=len(panel), arms={k: dict(status="no_connected_markers") for k in ARMS})
        panel.append(extra)
        self.assertEqual(summarize(panel, len(panel))["f1_guardrail"], "pending")
        extra["archived_status"] = "failed"
        result = summarize(panel, len(panel))
        self.assertEqual(result["f1_guardrail"], "within_margin")
        self.assertEqual(result["common_marker_failures"], [len(panel)-1])
        self.assertEqual(result["statistics"]["overall"]["means"]["exact"]["f1"], .8)
