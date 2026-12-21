import copy
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from audit_simulation_inputs import DERIVED, check_design, check_truth
from benchmark_tools.run_zombi_seeded import family_lengths
from confirmation import RESERVED, check_history, digest
from test_confirmation import history


class InputAudit(unittest.TestCase):
    def test_confirmation_labels_allowed_only_in_the_new_design(self):
        # Metadata only: do not draw a single reserved length or generate inputs.
        root = Path("/fixture")
        data = history(RESERVED)
        data["seeds"] = list(RESERVED)
        data["history_equivalence_checks"] = [
            dict(first=a+"_"+str(s), second=b+"_"+str(s)) for s in RESERVED
            for a,b in (("baseline", "divergent"), ("turnover", "divergent_turnover"))]
        for row in data["simulation_runs"]:
            label = f"{row['condition']}_{row['seed']}"
            row.update(label=label, native_output=str(root/"native"/label))
        for row in data["datasets"]:
            name, seed = row["condition"], str(row["seed"])
            if name in DERIVED:
                folder, parent = root/"derived"/seed/name, "baseline_"+seed
            else:
                parent = name+"_"+seed
                folder = root/"prepared"/parent
            row.update(parent=parent, truth=str(folder/"truth.json"), input=str(folder/"input"))
        check_design(root, data, RESERVED)
        with self.assertRaisesRegex(ValueError, "collision"):
            check_history(data, RESERVED)
        for key, change in (("datasets", dict(parent="wrong")),
                            ("history_equivalence_checks", dict(first="other")),
                            ("simulation_runs", dict(label="wrong"))):
            altered = copy.deepcopy(data)
            altered[key][0].update(change)
            with self.subTest(key=key), self.assertRaises(ValueError):
                check_design(root, altered, RESERVED)

    def test_extant_lengths_family_partition_and_pairs(self):
        with TemporaryDirectory() as folder:
            mapping = dict(schema_version=1, seed=7, lengths=family_lengths(7, ["1", "2"]))
            inputs = []
            for name, genes in (("a", {"F1__a": "1", "F2__c": "2"}), ("b", {"F1__b": "1"})):
                path = Path(folder)/(name+".fasta")
                path.write_text("".join(">"+k+"\n"+"A"*mapping["lengths"][v]+"\n" for k,v in genes.items()))
                inputs.append(dict(absolute_path=str(path), bytes=path.stat().st_size, sha256=digest(path)))
            truth = dict(extant_genes=3, species=["a", "b"], ortholog_pair_count=1,
                         ortholog_pairs=[["F1__a", "F1__b"]],
                         families={"1": ["F1__a", "F1__b"], "2": ["F2__c"]})
            self.assertEqual(check_truth(truth, inputs, mapping)["lengths"]["verified_sequences"], 3)
            with self.assertRaisesRegex(ValueError, "partition"):
                check_truth(dict(truth, families={"1": ["F1__a", "F1__b"]}), inputs, mapping)
            with self.assertRaisesRegex(ValueError, "cross-family"):
                check_truth(dict(truth, ortholog_pairs=[["F2__c", "F1__b"]]), inputs, mapping)
            with self.assertRaisesRegex(ValueError, "length"):
                check_truth(truth, inputs, dict(mapping, seed=8))
