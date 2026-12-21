import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import confirmation as c


def history(seeds):
    rows = [{"seed": s, "condition": name} for s in seeds for name in c.CONDITIONS]
    derived = [{"seed": s, "condition": name} for s in seeds
               for name in ("missing20", "uneven_taxa", "taxon_count_control")]
    return dict(datasets=rows + derived, simulation_runs=[
        dict(row, parameters={k: dict(values=dict(SEED=str(row["seed"]))) for k in "TGS"})
        for row in rows])


class TestConfirmation(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        prior = []
        for index, seeds in enumerate((c.SEEDS, c.VARIABLE_SEEDS)):
            path = self.root / f"historical-{index}.json"
            path.write_text(json.dumps(history(seeds)))
            prior.append(dict(path=str(path), sha256=c.digest(path)))
        builds = {"base": {"a.py": "before"}, "new": {"a.py": "after"}}
        self.freeze = dict(identity=dict(builds=builds))
        self.review = dict(base=c.BASE, new="c"*40, builds={k: c.build_digest(v) for k, v in builds.items()},
                           manifests=prior, prior_use=False, history_check="Checked fixtures",
                           timing_sha256="b"*64, research="f"*40)

    def test_history(self):
        c.verify_review(self.review, self.freeze)
        Path(self.review["manifests"][0]["path"]).write_text("{}")
        with self.assertRaisesRegex(ValueError, "manifest changed"):
            c.verify_review(self.review, self.freeze)

    def test_integrity(self):
        manifest = history(c.SEEDS)
        manifest["simulation_runs"][3]["parameters"]["S"]["values"]["SEED"] = "123"
        with self.assertRaisesRegex(ValueError, "label"):
            c.check_history(manifest, c.SEEDS)
        manifest["datasets"][0] = manifest["datasets"][1]
        with self.assertRaisesRegex(ValueError, "historical panel"):
            c.check_history(manifest, c.SEEDS)
        with self.assertRaisesRegex(ValueError, "collision"):
            c.check_history({}, c.RESERVED)

    def test_review(self):
        for change in (dict(prior_use=True), dict(history_check=" "), dict(new=c.BASE),
                       dict(builds={}), dict(manifests=self.review["manifests"][:1])):
            with self.subTest(change=change), self.assertRaises(ValueError):
                c.verify_review({**self.review, **change}, self.freeze)

    def test_no_materialization(self):
        review = self.root / "review.json"
        review.write_text(json.dumps(self.review))
        with patch.object(c, "_materialize") as materialize:
            (self.root / "freeze.json").write_text("{}")
            with self.assertRaisesRegex(ValueError, "freeze changed"):
                c.prepare(self.root, review, self.root)
            with patch.object(c, "checked", return_value=self.freeze):
                with patch.object(c.subprocess, "check_output", side_effect=[b"", "wrong-rev"]):
                    with self.assertRaisesRegex(ValueError, "research revision"):
                        c.prepare(self.root, review, self.root)
                with patch.object(c.subprocess, "check_output", return_value=b"modified"):
                    with self.assertRaisesRegex(ValueError, "clean research"):
                        c.prepare(self.root, review, self.root)
            materialize.assert_not_called()
