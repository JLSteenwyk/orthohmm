import gzip
import json
import os
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory
import unittest

from replay_qfo import compare, digest, endpoints, functional, infer, PRODUCTS, verify_replay


class QfoChecks(unittest.TestCase):
    def test_functional_denominators_and_raw_scores(self):
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            native = {}
            for key in ("GO", "EC", "FAS"):
                dest = folder/"results"/key
                dest.mkdir(parents=True)
                row = dict(metric_y=.5, metric_x=8 if key=="FAS" else 2, stderr_y=.25)
                native[key] = dict(native_participant=row)
                with gzip.open(dest/"sample_raw.txt.gz", "wt") as f:
                    if key == "FAS":
                        f.write("Acc1\tAcc2\tFAS\n")
                    else:
                        f.write(f"# {key} Similarities between orthologs from fixture\n"
                                "# Computing timestamp: now\n"
                                f"# Protein ID 1<tab>Protein ID 2<tab>{key} Similarity\n")
                    f.write("A\tB\t0.250000\nB\tC\t0.750000\n")
            evidence = functional(folder, native, 10)
            self.assertEqual(evidence["FAS"]["sample_fraction"], .25)
            self.assertEqual(evidence["FAS"]["fraction_of_submitted"], .2)
            self.assertEqual(evidence["EC"]["scored_pairs"], 2)
            self.assertEqual(evidence["GO"]["proteins"], 3)
            with self.assertRaisesRegex(ValueError, "relation count"):
                functional(folder, native, 7)
            for key, field, value in (("GO", "metric_x", 3), ("EC", "metric_y", .51),
                                      ("FAS", "metric_y", .49)):
                altered = {**native, key: dict(native_participant={
                    **native[key]["native_participant"], field: value})}
                with self.subTest(key=key), self.assertRaises(ValueError):
                    functional(folder, altered, 10)

    @unittest.skipUnless(shutil.which("mafft") and shutil.which("FastTree"), "requires phylogeny tools")
    def test_uncached_replay_and_evidence_readback(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            original = root/"archive"
            original.mkdir()
            reference = dict(mode="reconcile", species_tree_mode="infer",
                             species_tree_rooting="min_variance",
                             root_duplication_rule="species_overlap",
                             pair_orthology_rule="positive_paralogy",
                             membership_reconciliation=dict(policy="high_confidence_pair"),
                             results=dict(candidate_families=2, reconciled_families=1,
                                          species_tree_families=1))
            (original/"provenance_manifest.json").write_text(json.dumps(reference))
            for name in PRODUCTS:
                (original/name).touch()
            files = ["a.faa", "b.faa", "c.faa"]
            for i, name in enumerate("abc"):
                seq = "MAEWVEIYKSNPQLIFTVGRCALNKHDYQFES"
                seq = seq[:5+i] + "P" + seq[6+i:]
                content = f">{name}1\n{seq}\n>{name}2\n{seq}G\n"
                if i == 0:
                    content += f">a3\n{seq}RT\n"
                (root/files[i]).write_text(content)
            candidate = root/"candidate.txt"
            candidate.write_text("a1 b1 c1\na2 a3 b2 c2\n")
            receipt = dict(files=files, candidate=dict(path=str(candidate), sha256=digest(candidate)))
            policies = [{}, dict(fast_mafft=True), dict(retree_two=True)]
            if os.environ.get("TEST_KALIGN"):
                policies.append(dict(alternative=("kalign", os.environ["TEST_KALIGN"])))
            for i, options in enumerate(policies):
                with self.subTest(options=options):
                    out = root/str(i)
                    out.mkdir()
                    result = infer(receipt, original, root, [], "mafft", out, [0], **options)
                    verify_replay(out, result)
                    self.assertEqual(result["policy"] is not None, bool(options))
                    self.assertEqual(result["partition"]["prediction_genes"], 7)
                    if options:
                        with self.assertRaisesRegex(ValueError, "policy changed"):
                            verify_replay(out, dict(result, policy={}))
                        (out/"commands.jsonl").write_text("")
                    else:
                        (out/"orthohmm_phylogeny"/PRODUCTS[1]).write_text("")
                    with self.assertRaisesRegex(ValueError, "evidence changed"):
                        verify_replay(out, result)

    def test_gate_is_per_primary_endpoint_and_inclusive(self):
        values = {name: dict(f1=.8, precision=.8, recall=.8)
                  for name in ("VGNC F", "SwissTrees F", "TreeFam-A F")}
        new = {name: dict(scores) for name, scores in values.items()}
        new["VGNC F"].update(f1=.795, recall=.78)
        new["TreeFam-A F"]["f1"] = .6
        self.assertEqual(compare(values, new)["failed_primary"], [])
        new["SwissTrees F"]["f1"] = .79499
        result = compare(values, new)
        self.assertEqual(result["failed_primary"], ["SwissTrees F"])
        self.assertAlmostEqual(result["delta"]["VGNC F"]["recall"], -.02)
        new["SwissTrees F"]["precision"] = float("nan")
        with self.assertRaises(ValueError):
            compare(values, new)

    def test_axes_are_named_and_participant_checked(self):
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            for name in ("VGNC", "SwissTrees", "TreeFam-A"):
                dest = folder/"results"/name
                dest.mkdir(parents=True)
                row = dict(participant_id="example", metric_x=.9, metric_y=.6)
                data = dict(challenge_participants=[row],
                            visualization=dict(x_axis="PPV", y_axis="TPR"))
                path = dest/(name+".json")
                path.write_text(json.dumps(dict(datalink=dict(inline_data=data))))
            result = endpoints(folder, "example")["VGNC F"]
            self.assertAlmostEqual(result["f1"], .72)
            self.assertEqual(result["precision"], .9)
            self.assertEqual(result["recall"], .6)
            with self.assertRaisesRegex(ValueError, "participant"):
                endpoints(folder, "other")
            data["visualization"]["y_axis"] = "PPV"
            path.write_text(json.dumps(dict(datalink=dict(inline_data=data))))
            with self.assertRaisesRegex(ValueError, "axes"):
                endpoints(folder, "example")
