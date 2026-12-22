import io
import json
from contextlib import redirect_stdout
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import transfer_stability as transfer


class TransferTest(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.runtimes = dict.fromkeys(transfer.ARMS)
        self.allocation = dict(cpus=list(range(32)), job="100")

    def test_bound_inventory(self):
        source = self.root/"input"
        source.mkdir()
        name = "a.fasta"
        (source/name).write_text(">gene\nA\n")
        hashes = {name: transfer.digest(source/name)}
        record = self.root/"native/orthohmm_phylogeny/provenance_manifest.json"
        record.parent.mkdir(parents=True)
        transfer.save(record, dict(input_proteomes=[dict(filename=name, sha256=hashes[name])]))
        row = (1, 1, "input", "native", transfer.digest(record))
        with patch.dict(transfer.PANELS, fixture=row):
            self.assertEqual(transfer.inputs(self.root, "fixture"), (source, hashes))
            (source/"extra.fasta").touch()
            with self.assertRaisesRegex(ValueError, "inventory"):
                transfer.inputs(self.root, "fixture")
            record.write_text("{}")
            with self.assertRaisesRegex(ValueError, "provenance"):
                transfer.inputs(self.root, "fixture")

    def audit(self):
        return transfer.audit(self.root, {}, self.runtimes, "ygob", "phy")

    def test_exact_checks_and_different_alignments(self):
        left = dict(groups=1, partition="p", scientific_files="a")
        right = dict(left, scientific_files="b")
        with (patch.object(transfer, "evidence", side_effect=[left, right]),
              patch.object(transfer, "read", return_value=self.allocation),
              patch.object(transfer, "compare", return_value={}) as compare):
            self.assertEqual(self.audit()["differences"], ["scientific_files"])
            compare.assert_called_once_with(self.root/"base/result", self.root/"new/result",
                                            require_raw=True, require_leiden=True)

    def test_same_outputs_do_not_hide_raw_score_drift(self):
        with (patch.object(transfer, "evidence", return_value={"groups": 1}),
              patch.object(transfer, "read", return_value=self.allocation),
              patch.object(transfer, "compare", side_effect=ValueError("Raw Viterbi scores differ"))):
            self.assertEqual(self.audit()["differences"], ["Raw Viterbi scores differ"])

    def test_different_cores_or_job_rejected(self):
        for change in (dict(cpus=list(range(1, 33))), dict(job="101")):
            with (patch.object(transfer, "evidence", return_value={}),
                  patch.object(transfer, "read", side_effect=[self.allocation, dict(self.allocation, **change)]),
                  self.assertRaisesRegex(ValueError, "allocations")):
                self.audit()

    def test_requires_six_unchanged_successful_comparisons(self):
        good = dict(differences=[])
        for name in ("ygob", "three", "qfo"):
            for mode in ("seq", "phy"):
                folder = self.root/f"{name}-{mode}"
                folder.mkdir()
                transfer.save(folder/"comparison.json", good)
        with patch.object(transfer, "audit", return_value=good):
            output = io.StringIO()
            with redirect_stdout(output):
                transfer.summarize(self.root, {}, {})
            report = json.loads(output.getvalue())
            self.assertTrue(report["passed"])
            self.assertEqual(len(report["results"]), 6)
            (self.root/"three-phy/comparison.json").write_text("{}")
            (self.root/"qfo-seq/comparison.json").unlink()
            output = io.StringIO()
            with redirect_stdout(output), self.assertRaises(SystemExit):
                transfer.summarize(self.root, {}, {})
            report = json.loads(output.getvalue())
            self.assertFalse(report["passed"])
            for name in ("three-phy", "qfo-seq"):
                self.assertTrue(report["results"][name]["differences"])
