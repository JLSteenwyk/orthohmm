import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from panel_design import recheck_resources
from panel_run import CORES, digest, host_busy, measure, resources, siblings


class TimingResources(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.points = [
            dict(t=1, cpu=1, rss=8, anon=6, busy=10, sibling_busy=3, escaped=[]),
            dict(t=2, cpu=3, rss=15, anon=12, busy=35, sibling_busy=8, escaped=[15]),
            dict(t=3, cpu=4, rss=5, anon=4, busy=51, sibling_busy=11, escaped=[])]
        self.clocks = dict(start=1.01, stop=2.99, observer_start=.5, observer_stop=.75)

    def test_physical_affinity_and_cpu_mask_word_order(self):
        for cpu in (1, 33, 2):
            folder = self.root/f"cpu{cpu}/topology"
            folder.mkdir(parents=True)
            mask = "00000002,00000002" if cpu in (1,33) else "00000004,00000004"
            (folder/"thread_siblings").write_text(mask)
        self.assertEqual(siblings([1,2], self.root), {33,34})
        with self.assertRaisesRegex(ValueError, "overlapping"):
            siblings([1,33], self.root)

    def test_sibling_ticks_exclude_idle_wait_and_guest(self):
        stats = self.root/"stat"
        stats.write_text("cpu 10 20 30 40 50 60 70 80 90 100\n"
                         "cpu0 4 4 4 4 4 4 4 4 4 4\n"
                         "cpu1 1 2 3 4 5 6 7 8 9 10\nintr 5\n")
        hz = os.sysconf("SC_CLK_TCK")
        self.assertEqual(host_busy({1}, stats), (270/hz, 27/hz))
        with self.assertRaisesRegex(RuntimeError, "Missing sibling"):
            host_busy({2}, stats)

    def test_summary_reconstruction(self):
        timing = resources(self.points, self.clocks)
        self.assertEqual(timing["peak_rss_bytes"], 15)
        self.assertEqual(timing["peak_anon_bytes"], 12)
        self.assertEqual(timing["cpu_s"], 2.75)
        self.assertEqual(timing["affinity_violations"], 1)
        self.assertEqual(timing["busy_siblings"], 4)
        self.assertEqual(timing["other_busy_cores"], 19)
        self.assertAlmostEqual(timing["utilization"], 2.75 / (CORES*1.98))
        path = self.root/"samples.jsonl"
        path.write_text("".join(json.dumps(p)+"\n" for p in self.points))
        (self.root/"clocks.json").write_text(json.dumps(self.clocks))
        timing["samples_sha256"] = digest(path)
        meta = dict(cpus=list(range(CORES)), sibling_cpus=list(range(CORES,2*CORES)))
        recheck_resources(self.root, timing, meta)
        with self.assertRaisesRegex(ValueError, "summary"):
            recheck_resources(self.root, dict(timing, peak_anon_bytes=8), meta)
        with self.assertRaisesRegex(ValueError, "SMT"):
            recheck_resources(self.root, timing, dict(meta, sibling_cpus=meta["cpus"]))
        path.write_text("")
        with self.assertRaisesRegex(ValueError, "trace"):
            recheck_resources(self.root, timing, meta)

    def test_bad_samples_and_clock_bounds(self):
        for points in ([], self.points[:-1], self.points[::-1],
                       [self.points[0], dict(self.points[1], cpu=10), self.points[-1]],
                       [self.points[0], dict(self.points[1], busy=float("nan")), self.points[-1]]):
            with self.assertRaises(ValueError):
                resources(points, self.clocks)
        for clocks in (dict(self.clocks, start=0), dict(self.clocks, stop=3.1),
                       dict(self.clocks, observer_stop=5)):
            with self.assertRaises(ValueError):
                resources(self.points, clocks)

    def test_extra_launcher_or_unpinned_thread_stops_before_timing(self):
        for i, sample in enumerate([dict(processes=2, escaped=[]), dict(processes=1, escaped=[123])]):
            folder = self.root/str(i)
            folder.mkdir()
            with patch("panel_run.sample", return_value=sample), patch("panel_run.subprocess.Popen") as popen:
                with self.assertRaisesRegex(RuntimeError, "use exec"):
                    measure(folder, ["unused"], {}, None, None, set(), set())
                popen.assert_not_called()
            self.assertEqual(json.loads((folder/"samples.jsonl").read_text()), sample)
