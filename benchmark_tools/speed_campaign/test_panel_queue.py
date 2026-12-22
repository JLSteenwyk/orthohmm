"""Exercise submission and recovery without making live scheduler requests."""
from argparse import Namespace
from contextlib import redirect_stdout
import io
import json
from pathlib import Path
import shlex
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import panel_queue as q


class QueueTest(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory(prefix="timing panel ")
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.jobs = self.root/"jobs"
        self.jobs.mkdir()
        self.args = Namespace(root=self.root, blocks=3, retry=None, limit=108, submit=True)
        self.spec = dict(python="/folder name/python", archive="/archive")
        q.save(self.root/"freeze.json", dict(spec=self.spec, identity={"test": "abc"}))
        self.checksum = q.digest(self.root/"freeze.json")
        identity = patch.object(q, "fingerprint", return_value={"test": "abc"})
        self.identity = identity.start()
        self.addCleanup(identity.stop)
        output = patch.object(q.subprocess, "check_output")
        self.call = output.start()
        self.addCleanup(output.stop)
        self.out = io.StringIO()
        capture = redirect_stdout(self.out)
        capture.__enter__()
        self.addCleanup(capture.__exit__, None, None, None)

    def test_dry_run_then_sequential_chain(self):
        self.args.submit = False
        q.dispatch(self.args)
        self.assertEqual(len(self.out.getvalue().splitlines()), 54)
        self.call.assert_not_called()
        self.assertFalse(list(self.jobs.iterdir()))
        self.args.submit = True
        self.call.side_effect = [f"{i};local\n" for i in range(100, 154)]
        q.dispatch(self.args)
        for i in range(54):
            entry = json.loads((self.jobs/f"{i:05d}.json").read_text())
            cmd = entry["command"]
            self.assertEqual(entry["job"], str(i+100))
            self.assertEqual(entry["index"], i)
            self.assertIn("--mem=128G", cmd)
            self.assertIn("--cpus-per-task=32", cmd)
            self.assertIn("--hint=nomultithread", cmd)
            self.assertIn("--kill-on-invalid-dep=yes", cmd)
            self.assertEqual([s for s in cmd if s.startswith("--dependency")],
                             [f"--dependency=afterok:{99+i}"] if i else [])
            launch = shlex.split(cmd[-1])
            self.assertEqual(launch[:2], ["exec", "env"])
            self.assertEqual(launch[-4:], ["worker", str(self.root), str(i), self.checksum])

    def test_worker_pins_each_method_to_the_right_prefix(self):
        spec = dict(self.spec, base="/old", new="/candidate", of="/comparator",
                    famsa=None, path="/tools", gene_strategy="retree2")
        builds = {name: {"code": name} for name in ("base", "new", "of")}
        frozen = dict(spec=spec, inputs={"4": {"A": "sha"}}, identity=dict(builds=builds))

        def measure(args):
            key = args.method.split("-")[0]
            self.assertEqual(args.prefix, Path(spec[key]))
            self.assertEqual(args.gene_strategy, "retree2" if args.method == "new-phy" else "auto")
            self.assertEqual(q.os.environ["PATH"], "/tools")
            self.assertFalse(args.diagnostic)
            args.dest.mkdir()
            q.save(args.dest/"manifest.json", dict(code=builds[key]))

        with patch.dict(q.os.environ), patch.object(q, "checked", return_value=frozen), \
                patch.object(q, "inputs", return_value=(None, {"A": "sha"})) as inputs, \
                patch.object(q, "run", side_effect=measure) as run:
            for i, row in enumerate(q.schedule(3)[:6]):
                q.worker(self.root, i, self.checksum)
                args = run.call_args.args[0]
                self.assertEqual((args.dest.name, args.size, args.method),
                                 (row["directory"], row["size"], row["method"]))
            inputs.return_value = (None, {"A": "changed"})
            with self.assertRaisesRegex(ValueError, "inputs changed"):
                q.worker(self.root, 0, self.checksum)
            self.assertEqual(run.call_count, 6)

    def test_four_way_freeze_controls_dispatch_and_resume(self):
        freeze = q.read(self.root/"freeze.json")
        freeze["spec"]["head_to_head"] = True
        (self.root/"freeze.json").write_text(json.dumps(freeze))
        self.call.side_effect = [str(i) for i in range(100, 136)]
        q.dispatch(self.args)
        self.assertEqual(self.call.call_count, 36)
        self.assertIn("b1-04-new-seq", self.out.getvalue())
        self.assertNotIn("base-", self.out.getvalue())
        self.assertIn("afterok:134", str(self.call.call_args))
        self.call.side_effect = ["100|COMPLETED|0:0\n" + "".join(
            f"{i}|CANCELLED|0:0\n" for i in range(101, 136))]
        folder = self.root/"b1-04-new-seq"
        folder.mkdir()
        q.save(folder/"manifest.json", dict(job="100"))
        q.save(folder/"validation.json", {})
        self.assertEqual(q.resume(self.root, q.digest(self.root/"freeze.json"), "101"), (1, 36))

    def test_retry_preserves_failed_attempt_and_skips_cancelled_children(self):
        self.args.limit = 3
        self.call.side_effect = ["11", "12", "13"]
        q.dispatch(self.args)
        first, second = [self.root/r["directory"] for r in q.schedule(3)[:2]]
        first.mkdir()
        q.save(first/"manifest.json", dict(job="11"))
        q.save(first/"validation.json", {})
        second.mkdir()
        q.save(second/"manifest.json", dict(job="12"))
        report = "11|COMPLETED|0:0\n12|TIMEOUT|0:9\n13|CANCELLED by 1|0:0\n"
        self.call.side_effect = [report, report, "14"]
        with self.assertRaisesRegex(ValueError, "12"):
            q.dispatch(self.args)
        self.args.retry = "12"
        self.args.limit = 1
        q.dispatch(self.args)
        self.assertEqual(q.read(self.jobs/"00003.json")["index"], 1)
        self.assertEqual(q.read(self.jobs/"failed-12"/"manifest.json")["job"], "12")
        self.assertFalse(second.exists())
        self.assertTrue(first.exists())
        second.mkdir()
        q.save(second/"manifest.json", dict(job="14"))
        q.save(second/"validation.json", {})
        self.call.side_effect = [report + "14|COMPLETED|0:0\n"]
        self.assertEqual(q.resume(self.root, self.checksum, None), (2, 4))

    def test_never_overwrite_validated_run(self):
        self.args.limit = 1
        self.call.side_effect = ["11", "11|FAILED|1:0\n"]
        q.dispatch(self.args)
        folder = self.root/q.schedule(3)[0]["directory"]
        folder.mkdir()
        q.save(folder/"validation.json", {})
        self.args.retry = "11"
        with self.assertRaisesRegex(ValueError, "validated"):
            q.dispatch(self.args)

    def test_no_retry_on_uncertainty(self):
        for output in ("", "123|RUNNING|0:0\n", "123|PENDING|0:0\n",
                       "123|COMPLETED|0:0\n123|COMPLETED|0:0\n"):
            self.call.return_value = output
            with self.assertRaises(ValueError):
                q.terminal(["123"])
        self.call.return_value = "not a job ID"
        with self.assertRaisesRegex(ValueError, "sbatch"):
            q.dispatch(self.args)
        self.call.reset_mock()
        with self.assertRaisesRegex(ValueError, "Unconfirmed"):
            q.dispatch(self.args)
        self.call.assert_not_called()

    def test_freeze_and_extension_guard(self):
        with self.assertRaisesRegex(ValueError, "freeze changed"):
            q.checked(self.root, "not the frozen sum")
        self.identity.return_value = {}
        with self.assertRaisesRegex(ValueError, "Frozen tools"):
            q.dispatch(self.args)
        self.identity.return_value = {"test": "abc"}
        self.args.blocks = 6
        rows = [dict(r, wall_s=(1. if r["method"].startswith("new") else 3.),
                     cpu_s=1., peak_anon_bytes=1, peak_rss_bytes=1, task_memory_peak_bytes=1,
                     other_busy_cores=0., busy_siblings=0., utilization=.8)
                for r in q.schedule(3)]
        with patch.object(q, "read_runs", return_value=rows), patch.object(
                q, "resume", return_value=(54, 54)):
            with self.assertRaisesRegex(ValueError, "Extension"):
                q.dispatch(self.args)
            self.call.assert_not_called()
            for r in rows:
                if r["size"] == 8 and r["method"] == "new-phy":
                    r["wall_s"] = 3.1
            self.args.limit = 1
            self.call.return_value = "42"
            q.dispatch(self.args)
            self.assertEqual(q.read(self.jobs/"00054.json")["index"], 54)
