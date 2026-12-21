import copy
import unittest

from simulation_audit import summarize
from simulation_screen import ARMS, CONDITIONS, FAILURE, check_arms, failure


def rows():
    checks = {name: name for name in ("phylogeny_candidate_superfamilies.txt",
                                      "phylogeny_candidate_merges.json", "orthohmm_edges.txt")}
    return [dict(index=i, condition=condition, archived_status="complete",
                 arms={k: dict(status="complete", checks=checks.copy(),
                               score=dict(precision=.8, recall=.8, f1=.8)) for k in ARMS})
            for i, condition in enumerate(CONDITIONS)]


class SimulationChecks(unittest.TestCase):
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
