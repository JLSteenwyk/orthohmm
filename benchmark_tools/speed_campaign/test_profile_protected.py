from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase
from unittest.mock import patch

from audit_protected import commands, settings, TREE
from profile_protected import configure, phy, profile


class ProfileChecks(TestCase):
    def test_requires_canonical_phy_alone(self):
        for flags, other in (([], None), (["--phylogeny"], None),
                             (["--phylogeny", "--search_result_order"], "exact")):
            with self.assertRaises(ValueError):
                configure(None, other, None, dict(flags=flags))

    def test_require_cpu_count_and_normalize_only_run_directory(self):
        def config(path, cpus):
            return settings(Path(path), dict(cpus=cpus, flags=[path+"/input", "-c", "2"],
                            python="exe", inputs={"a":"x"}, code={"a":"z"}, trial={"tools":{}}))
        self.assertEqual(config("/first", [3,4]), config("/second", [1,2]))
        for cpus in ([3], [3,3], [3,4,5]):
            with self.assertRaises(ValueError):
                config("/first", cpus)

    def test_inspect_real_dispatch_and_complete_log(self):
        with TemporaryDirectory() as tmp:
            run = Path(tmp)
            tree = run/"out"/TREE
            files = ["candidate_fastas/F.faa", "species_tree_inference/candidate_fastas/F.faa"]
            for name in files:
                path = tree/name
                path.parent.mkdir(parents=True)
                path.write_text(">g1\nAC\n>g2\nMK\n")
            def mock_run(cmd, target, role):
                target.write_text(Path(cmd[-1]).read_text())
            with patch.object(phy, "_run_to_file", mock_run), profile(run):
                for name, role in zip(files, ("alignment", "species-tree family alignment")):
                    phy._run_to_file(phy._aligner_command("mafft", tree/name), tree/"out.faa", role)
            log = run/"out/protected.jsonl"
            text = log.read_text()
            self.assertEqual(len(commands(run, "mafft", files)), 64)
            for changed in (text.replace("--auto", "--retree"), text.replace("--maxiterate", "--auto"),
                            text.splitlines()[0], text+text):
                log.write_text(changed)
                with self.assertRaises(ValueError):
                    commands(run, "mafft", files)
