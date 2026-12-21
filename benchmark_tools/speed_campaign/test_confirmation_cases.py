import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from confirmation_cases import alignment_checks, check_flags, prepared, digest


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
        flags += ["--phylogeny", "reconcile", "--species_tree_mode", "infer",
                  "--aligner", "mafft", "--tree_builder", "FastTree",
                  "--phylogeny_candidates", "satellite_v2", "--phylogeny_root_rule",
                  "species_overlap", "--phylogeny_pair_rule", "positive_paralogy",
                  "--species_tree_rooting", "min_variance"]
        check_flags(root, "base-phy", flags)
        with self.assertRaisesRegex(ValueError, "command"):
            check_flags(root, "new-phy", flags, "retree2")
        trial = flags+["--mafft_gene_strategy", "retree2"]
        check_flags(root, "new-phy", trial, "retree2")
        for arm in ("base-phy", "base-seq", "new-seq"):
            with self.assertRaises(ValueError):
                check_flags(root, arm, trial, "retree2")

    @patch("confirmation_cases.marker_hashes", return_value={"species_tree.rooted.nwk":"abc"})
    def test_marker_and_gene_commands_have_distinct_roles(self, markers):
        with TemporaryDirectory() as folder:
            root = Path(folder)
            trees = root/"out/orthohmm_phylogeny"
            marker = trees/"species_tree_inference"
            for parent in (trees, marker):
                for name in ("candidate_fastas", "alignments"):
                    (parent/name).mkdir(parents=True)
                    (parent/name/"F.faa").write_text(">a\nMK\n>b\nMR\n")
            (trees/"provenance_manifest.json").write_text("{}")
            (root/"trace").mkdir()
            trace = root/"trace"/"a.jsonl"
            meta = dict(aligner="mafft", tree_builder="FastTree")
            gene = ["mafft", "--thread", "1", "--retree", "2", "--maxiterate", "2", "--anysymbol"]
            auto = ["mafft", "--thread", "1", "--auto", "--anysymbol"]
            rows = [
                dict(stage="alignment", family="F", command=gene+[str(trees/"candidate_fastas/F.faa")]),
                dict(stage="species-tree family alignment", family="F",
                     command=auto+[str(marker/"candidate_fastas/F.faa")]),
                dict(stage="gene-tree inference", family="F.raw",
                     command=["FastTree","-lg",str(trees/"alignments/F.faa")]),
                dict(stage="species-tree inference", family="species_tree.raw",
                     command=["FastTree","-lg",str(marker/"species_tree_alignment.faa")])]

            def check(records):
                trace.write_text("".join(json.dumps(r)+"\n" for r in records))
                return alignment_checks(root, "retree2", meta, ["A", "B"])
            self.assertEqual(check(rows), check(list(reversed(rows))))
            wrong = dict(rows[1], command=gene+[rows[1]["command"][-1]])
            for bad in (rows[:-1], rows+rows[:1], [rows[0],wrong,*rows[2:]]):
                with self.assertRaisesRegex(ValueError, "command"):
                    check(bad)
            (trees/"alignments/F.faa").write_text(">a\nMQ\n>b\nMR\n")
            with self.assertRaisesRegex(ValueError, "residues"):
                check(rows)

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
