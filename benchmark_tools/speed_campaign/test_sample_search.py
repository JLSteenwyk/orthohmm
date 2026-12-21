import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from audit_sample_search import audit
from profile_cli import digest


class SampleSearchTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.runs = [self.root/str(i) for i in range(4)]
        sites = list("abcdefghijkl")
        files = dict.fromkeys(sites, "test")
        pairs = [(q, sites[(i+5) % 12]) for i, q in enumerate(sites)]
        mock = patch("audit_sample_search.inputs", return_value=(None, files))
        mock.start()
        self.addCleanup(mock.stop)
        for root, arm in zip(self.runs, "ABBA"):
            (root/"trace").mkdir(parents=True)
            (root/"csrc").mkdir()
            code = {}
            for name in ("engine.py", "csrc/hmm_viterbi.so", "csrc/kmer_prefilter.so"):
                (root/name).write_text(arm)
                code[name] = digest(root/name)
            manifest = dict(inputs=files, pairs=pairs, cpus=list(range(4)), code=code,
                            count=1, search=str(root))
            (root/"manifest.json").write_text(json.dumps(manifest))
            rows = [dict(stage="batch_viterbi_multipair_c", scored_pairs=12,
                         max_width=8, seconds=1, cpu=2)]
            for q, t in pairs:
                rows.append(dict(stage="batch_estimate_evalues", seconds=1, cpu=2,
                                 raw=dict(count=1, sha256="raw")))
                rows.append(dict(stage="_filter_significant_indexed", seconds=1, cpu=2,
                                 query=q, target=t, count=1, kept=1, hits={}, candidates={}))
            (root/"trace/1.jsonl").write_text("".join(json.dumps(r)+"\n" for r in rows))

    def test_all_arms_must_agree_before_reporting_times(self):
        self.assertEqual([r["hits"] for r in audit(self.root, self.runs)], [12]*4)
        path = self.runs[-1]/"trace/1.jsonl"
        path.write_text(path.read_text().replace('"sha256": "raw"', '"sha256": "changed"', 1))
        with self.assertRaisesRegex(ValueError, "scientific output changed"):
            audit(self.root, self.runs)

    def test_reused_run_or_changed_binary(self):
        with self.assertRaisesRegex(ValueError, "independent"):
            audit(self.root, self.runs[:2]*2)
        (self.runs[-1]/"csrc/hmm_viterbi.so").write_text("changed")
        with self.assertRaisesRegex(ValueError, "Build mismatch"):
            audit(self.root, self.runs)

    def test_qfo_rejects_orthobench_receipts(self):
        names = {f"proteome_{i:02d}.fa": "test" for i in range(78)}
        with patch("sample_search.qfo_inputs", return_value=(None, names)):
            with self.assertRaisesRegex(ValueError, "Wrong sample"):
                audit(self.root, self.runs, qfo=True)
