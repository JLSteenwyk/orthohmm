import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from confirmation_cases import check_flags, prepared, digest


class SimulationCases(unittest.TestCase):
    def test_exact_cli_flags(self):
        root = Path("/data/arm")
        flags = ["/data/arm/input", "-o", "/data/arm/out", "-c", "4",
                 "--threads_per_worker", "4", "--accuracy_profile", "high_sensitivity",
                 "--clustering", "leiden", "--cpm_resolution", "0.1", "--stop", "infer",
                 "--metrics_json", "/data/arm/metrics.json", "--search_result_order", "canonical"]
        check_flags(root, "base-seq", flags)
        with self.assertRaisesRegex(ValueError, "command"):
            check_flags(root, "new-phy", flags)
        with self.assertRaisesRegex(ValueError, "command"):
            check_flags(root, "base-seq", flags[:-1]+["arrival"])
        with self.assertRaisesRegex(ValueError, "command"):
            check_flags(root, "new-seq", flags+["--threads_per_worker", "8"])

    def test_input_receipts(self):
        with TemporaryDirectory() as folder:
            root = Path(folder)
            source = root/"input"
            source.mkdir()
            inputs = []
            for name in ("a", "b"):
                path = source/(name+".fasta")
                path.write_text(">"+name+"1\nGT\n")
                inputs.append(dict(path="input/"+path.name, bytes=path.stat().st_size, sha256=digest(path)))
            truth = root/"truth.json"
            data = dict(species=["a","b"], extant_genes=2, ortholog_pairs=[["a1","b1"]],
                        ortholog_pair_count=1, inputs=inputs)
            truth.write_text(json.dumps(data))
            evidence = dict(truth=digest(truth), inputs={str(root/r["path"]):r["sha256"] for r in inputs},
                            species=2, lengths=dict(verified_sequences=2))
            row = dict(input=str(source), truth=str(truth))
            self.assertEqual(prepared(row, evidence)[1], {"a1":"a", "b1":"b"})
            with self.assertRaisesRegex(ValueError, "universe"):
                prepared(row, dict(evidence, species=3))
            with self.assertRaisesRegex(ValueError, "manifest changed"):
                prepared(row, dict(evidence, truth="other"))
            with self.assertRaisesRegex(ValueError, "simulation files"):
                path.write_text(">b1\nGA\n")
                prepared(row, evidence)
