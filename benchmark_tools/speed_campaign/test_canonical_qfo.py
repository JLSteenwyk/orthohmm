from copy import deepcopy
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from benchmark_tools.prepare_ob_candidate_neighborhood import record
from canonical_qfo import owners_for, stage, verify_candidates, verify_order


class CanonicalQfo(unittest.TestCase):
    def setUp(self):
        self.owners = {"a": "z.fa", "b": "a.fa"}
        self.arrival = (["a", "b"], np.array([0, 1], np.int32),
                        np.array([0, 0, 0, 1, 1]), np.array([0, 1, 1, 0, 1]),
                        np.array([1., 2., 3., 4., 0.]))
        self.ordered = (*self.arrival[:2], *(x[[4, 3, 1, 2, 0]] for x in self.arrival[2:]))

    def verify(self):
        return verify_order(self.arrival, self.ordered, self.owners)

    def test_order_by_file_not_label(self):
        self.assertEqual(self.verify(), dict(genes=2, species=2, blocks=4, hits=5))
        with self.assertRaisesRegex(ValueError, "hit order"):
            verify_order(self.arrival, self.arrival, self.owners)

    def test_stage_exact_files_once(self):
        with TemporaryDirectory() as d:
            paths = [Path(d)/name for name in self.owners.values()]
            for path, name in zip(paths, self.owners):
                path.write_text(f">{name} gene\nM\n")
            (Path(d)/"staging_manifest.json").write_text("{}")
            expected = {p.name: record(p)["sha256"] for p in paths}
            destination = Path(d)/"new"
            stage(paths, expected, destination)
            self.assertEqual(owners_for(destination.iterdir()), self.owners)
            with self.assertRaises(FileExistsError):
                stage(paths, expected, destination)
            paths[0].write_bytes(paths[1].read_bytes())
            with self.assertRaisesRegex(ValueError, "Staged"):
                stage(paths, expected, Path(d)/"modified")
            with self.assertRaisesRegex(ValueError, "Duplicate"):
                owners_for(paths)

    def test_within_block_order(self):
        self.ordered[-1][2:4] = [3., 2.]
        with self.assertRaisesRegex(ValueError, "hit order"):
            self.verify()

    def test_exact_score_bits(self):
        self.ordered[-1][0] = -0.0
        with self.assertRaisesRegex(ValueError, "values"):
            self.verify()

    def test_missing_pair(self):
        self.arrival = (*self.arrival[:2], *(x[:-1] for x in self.arrival[2:]))
        self.ordered = (*self.ordered[:2], *(x[1:] for x in self.ordered[2:]))
        with self.assertRaisesRegex(ValueError, "Missing"):
            self.verify()

    def test_registry_and_shape(self):
        with self.assertRaisesRegex(ValueError, "registry"):
            verify_order(self.arrival, (["b", "a"], *self.ordered[1:]), self.owners)
        self.ordered = (*self.ordered[:-1], self.ordered[-1].astype(np.float32))
        with self.assertRaisesRegex(ValueError, "layout"):
            self.verify()

    def test_replay_preserves_all_inputs(self):
        with TemporaryDirectory() as d:
            path, other = Path(d)/"first", Path(d)/"other"
            path.write_bytes(b"abc")
            other.write_bytes(b"bac")
            expansion = dict(profile="satellite_v2", parameters={}, merges=1, seed_families=2,
                             candidate_families=1, iterations=1, directed_relations=2,
                             membership_policy="high_confidence_pair",
                             seed_sidecar=str(path), candidate_checkpoint=str(path))
            reference = dict(candidate_partition=record(path), membership_constraints=record(path),
                             expansion=expansion)
            verify_candidates(reference, deepcopy(reference))
            for key in ("membership_constraints", "candidate_partition", "parameters",
                        "seed_sidecar", "candidate_checkpoint"):
                changed = deepcopy(reference)
                if key in reference:
                    changed[key] = record(other)
                else:
                    changed["expansion"][key] = str(other)
                with self.assertRaisesRegex(ValueError, key):
                    verify_candidates(reference, changed)
