import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from panel_check import validate, of_times
from panel_run import METHODS, command_for
from panel_design import order, schedule, summarize, SIZES


def log(events):
    return "".join(f"2026-12-21 12:00:{i:02d} : {event}\n" for i, event in enumerate(events))


class PanelTest(unittest.TestCase):
    def test_balanced_design(self):
        plan = schedule(3)
        self.assertEqual(len(plan), 54)
        self.assertEqual(schedule(6)[:54], plan)
        self.assertEqual(len({r["directory"] for r in plan}), len(plan))
        for size in SIZES:
            for method in METHODS:
                positions = [order(size, b).index(method) for b in range(6)]
                self.assertEqual(sorted(positions), list(range(6)))
                self.assertEqual(len(set(positions[:3])), 3)
                self.assertIn(sum(positions[:3]), (7, 8))

    def test_within_block_ratios(self):
        rows = [dict(r, wall_s=20., cpu_s=1., peak_anon_bytes=6, peak_rss_bytes=8,
                     task_memory_peak_bytes=10, other_busy_cores=0., utilization=.5, partition="p")
                for r in schedule(3) if r["size"] == 4]
        for r in rows:
            b = r["block"] - 1
            if r["method"] == "new-seq":
                r["wall_s"] = [4, 20, 10][b]
                r["peak_anon_bytes"] = 8
            if r["method"] == "of-phy":
                r["wall_s"] = [40, 10, 30][b]
            if r["method"] == "new-phy":
                r["wall_s"] = 19.
                r["pairs"] = str(b)
        report = summarize(rows)[4]
        self.assertFalse(report["methods"]["new-phy"]["consistent_outputs"])
        ratios = report["contrasts"]
        self.assertEqual(ratios["of-phy/new-seq"]["wall"]["observations"], [10, .5, 3])
        self.assertTrue(ratios["of-phy/new-seq"]["need_three_more"])
        self.assertTrue(ratios["base-phy/new-phy"]["need_three_more"])
        self.assertTrue(ratios["base-seq/new-seq"]["check_memory"])
        for bad in (rows[:-1], rows + rows[:1], []):
            with self.assertRaises(ValueError):
                summarize(bad)

    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.input = self.root/"input"
        self.input.mkdir()
        (self.input/"A.faa").write_text(">x\nMKTA\n")
        (self.input/"B.faa").write_text(">y\nMKTY\n")
        self.base = self.root/"out/Results_today"
        self.work = self.base/"WorkingDirectory"
        self.work.mkdir(parents=True)
        (self.work/"SpeciesIDs.txt").write_text("0: A.faa\n1: B.faa\n")
        (self.work/"SequenceIDs.txt").write_text("0_0: x\n1_0: y\n")
        (self.work/"clusters_OrthoFinder_I1.2.txt_id_pairs.txt").write_text(
            "(mclmatrix\nbegin\n0 0_0 1_0 $\n)\n")
        self.groups = self.base/"Orthogroups/Orthogroups.txt"
        self.groups.parent.mkdir()
        self.groups.write_text("OG000: x y\n")
        self.events = ["Starting OrthoFinder v3.1.5", "Done all-versus-all sequence search",
                       "Ran MCL", "Done orthogroups"]
        (self.root/"native.log").write_text(log(self.events))

    def test_of_seq(self):
        result = validate(self.root, "of-seq")
        self.assertEqual(result["mcl"], result["partition"])
        self.assertEqual(result["genes"], 2)
        self.groups.write_text("OG000: x\nOG001: y\n")
        with self.assertRaisesRegex(ValueError, "pre-phylogenetic"):
            validate(self.root, "of-seq")
        self.groups.write_text("OG000: x\n")
        with self.assertRaisesRegex(ValueError, "universe"):
            validate(self.root, "of-seq")

    def test_reject_mislabeled_runs(self):
        with self.assertRaisesRegex(ValueError, "entered phylogenetic"):
            of_times(log(self.events + ["Starting MSA/Trees"]), False)
        with self.assertRaisesRegex(ValueError, "Missing"):
            validate(self.root, "of-phy")
        with self.assertRaisesRegex(ValueError, "Missing"):
            of_times(log(self.events[1:]), False)

    def test_oh(self):
        (self.root/"metrics.json").write_text(json.dumps(dict(status="complete",
            metadata=dict(accuracy_profile="high_sensitivity"), stages=dict(search=dict(wall_s=20)))))
        (self.root/"out/orthohmm_orthogroups.txt").write_text("OG0: y x\n")
        self.assertEqual(validate(self.root, "base-seq")["partition"],
                         validate(self.root, "of-seq")["partition"])
        with self.assertRaisesRegex(ValueError, "wrong OrthoHMM"):
            validate(self.root, "new-phy")
        (self.root/"out/orthohmm_phylogeny").mkdir()
        with self.assertRaisesRegex(ValueError, "Unexpected phylogeny"):
            validate(self.root, "base-seq")

    def test_arguments(self):
        for method in METHODS:
            cmd = command_for(method, self.root, "exe", "mafft")
            self.assertIn("32", cmd)
            if method.startswith("of-"):
                self.assertEqual("-og" in cmd, method == "of-seq")
                self.assertEqual("--no-fix-files" in cmd, method == "of-seq")
            else:
                self.assertIn("high_sensitivity", cmd)
                self.assertEqual("--phylogeny" in cmd, method.endswith("-phy"))
                self.assertEqual("satellite_v2" in cmd, method.endswith("-phy"))
                self.assertNotIn("--start", cmd)
