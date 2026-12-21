import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from simulation_sequence import check_run, SEQUENCE_METHOD, source_code


class SequenceSimulationTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.run = Path(tmp.name)
        (self.run/"input").mkdir()
        (self.run/"input/A.fa").touch()
        self.build = dict(package="prefix", code={"engine.py": "abc"})
        self.manifest = dict(**self.build, inputs={"A.fa": "sha"}, cpus=[0, 1, 2, 3],
                             flags=["-c", "4", "--search_result_order", "canonical"])
        self.prepared = ("case", {}, [{"absolute_path": "/archive/A.fa", "sha256": "sha"}],
                         {"gene": "A"}, ["A"])

    def check(self):
        (self.run/"manifest.json").write_text(json.dumps(self.manifest))
        return check_run(self.run, self.build, self.prepared)

    def test_sequence_only_scoring(self):
        with patch("simulation_sequence.oh_check", return_value={"stages_wall_s": {}}) as check, \
                patch("simulation_sequence.score", return_value={"f1": .9}) as score:
            self.assertEqual(self.check(), dict(score={"f1": .9}, checks={}))
            check.assert_called_once_with(self.run, False, {"gene"})
            score.assert_called_once_with(self.run/"out", {}, {"gene": "A"}, ["A"], SEQUENCE_METHOD)

    def test_reject_wrong_input_or_code(self):
        for key in ("inputs", "package", "code"):
            with self.subTest(key=key), patch.dict(self.manifest, {key: "other"}):
                with self.assertRaisesRegex(ValueError, "input or build"):
                    self.check()
        (self.run/"input/B.fa").touch()
        with self.assertRaisesRegex(ValueError, "input or build"):
            self.check()

    def test_no_trees_or_arrival_order(self):
        self.manifest["flags"] += ["--phylogeny", "reconcile"]
        with self.assertRaisesRegex(ValueError, "Seq settings"):
            self.check()
        self.manifest["flags"][3:] = ["arrival"]
        with self.assertRaisesRegex(ValueError, "Seq settings"):
            self.check()

    def test_missing_native_build(self):
        with self.assertRaisesRegex(ValueError, "Missing CPU kernel"):
            source_code(self.run)
