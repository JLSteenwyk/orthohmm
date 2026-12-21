import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from audit_policies import commands, summarize
from simulation_policies import CONDITIONS, METHODS, UPSTREAM, check
from simulation_policy_cli import options


def case(i, condition):
    arms = {arm:dict(status="complete", score=dict(f1=.8, precision=.8, recall=.8))
            for arm in METHODS}
    return dict(index=i, arms=arms, condition=condition, archived_status="complete", fallbacks=0)


class SimulationPolicies(unittest.TestCase):
    def test_dispatch(self):
        self.assertEqual(options("kalign", "/kalign"), {"alternative": ("kalign", "/kalign")})
        for policy in ("fast_mafft", "retree_two"):
            self.assertEqual(options(policy, "unused"), {policy: True})
        with self.assertRaises(ValueError):
            options("reference", "unused")

    def test_unchanged_reference_seeds_graph_and_status(self):
        arms = case(0, CONDITIONS[0])["arms"]
        records = {arm:dict.fromkeys(UPSTREAM, "digest") for arm in METHODS}
        check(arms, records, arms["exact"])
        with self.assertRaisesRegex(ValueError, "reference"):
            check(arms, records, {})
        for field in UPSTREAM:
            records["kalign"][field] = "different"
            with self.assertRaisesRegex(ValueError, "Upstream"):
                check(arms, records, arms["exact"])
            records["kalign"][field] = "digest"
        arms["retree_two"] = dict(status="no_connected_markers")
        with self.assertRaisesRegex(ValueError, "completion"):
            check(arms, records, arms["exact"])

    def test_boundary_and_condition_review_are_separate(self):
        rows = [case(i, condition) for i,condition in enumerate(CONDITIONS)]
        for x in rows:
            x["arms"]["kalign"]["score"]["f1"] = .795
            x["arms"]["fast_mafft"]["score"]["f1"] = .79499
        rows[0]["arms"]["retree_two"]["score"]["recall"] = .76
        n = len(rows)
        report = summarize(rows, n, False)
        self.assertEqual(report["f1_guardrail"], dict(kalign="within_margin",
                         retree_two="within_margin", fast_mafft="reject"))
        self.assertIn(CONDITIONS[0], report["review"]["retree_two"])
        self.assertNotIn("f1_guardrail", summarize(rows, n, True))
        self.assertEqual(summarize(rows[:-1], n, False)["f1_guardrail"]["kalign"], "pending")
        with self.assertRaises(ValueError):
            summarize(rows+[rows[0]], n, False)

    def test_common_failure_unscored_but_completion_drift_blocks(self):
        rows = [case(i, condition) for i,condition in enumerate(CONDITIONS)]
        n = len(rows)
        extra = dict(index=n, condition=CONDITIONS[0], archived_status="failed",
                     arms={arm:dict(status="no_connected_markers") for arm in METHODS})
        report = summarize(rows+[extra], n+1, False)
        self.assertEqual(report["completed"], n)
        self.assertEqual(report["common_marker_failures"], [n])
        self.assertEqual(report["statistics"]["overall"]["means"]["kalign"]["f1"], .8)
        extra["archived_status"] = "complete"
        self.assertEqual(summarize(rows+[extra], n+1, False)["f1_guardrail"]["kalign"], "pending")
        del extra["arms"]["kalign"]
        with self.assertRaises(ValueError):
            summarize(rows+[extra], n+1, False)

    def test_missing_duplicate_or_wrong_command_rejected(self):
        with TemporaryDirectory() as tmp:
            run = Path(tmp)
            meta = dict(screen="s", tools={"/bin/mafft":"m"})
            folder = run/"out/orthohmm_phylogeny/candidate_fastas"
            folder.mkdir(parents=True)
            family = folder/"Family.faa"
            family.touch()
            (run/"out/policy.json").write_text(json.dumps(dict(programs=meta["tools"],source="s")))
            log = run/"out/commands.jsonl"
            row = dict(path=str(family), command=["/bin/mafft","--thread","1","--retree","1",
                                                 "--maxiterate","0","--anysymbol",str(family)])
            line = json.dumps(row)+"\n"
            log.write_text(line)
            self.assertEqual(commands(run,"fast_mafft",meta), 0)
            for value in ("", line*2, json.dumps(dict(row,command=["/bin/mafft"]))):
                log.write_text(value)
                with self.assertRaises(ValueError):
                    commands(run,"fast_mafft",meta)
