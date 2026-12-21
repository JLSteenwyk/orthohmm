import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from panel_design import verify_frozen_run
from panel_run import METHODS, command_for, check_alignment_policy
from strategy_pilot import verify_settings, digest


class GeneStrategy(unittest.TestCase):
    def test_effective_alignment(self):
        with TemporaryDirectory() as tmp:
            aligner, builder = (Path(tmp)/x for x in ("mafft", "FastTree"))
            aligner.write_text("mafft")
            builder.write_text("FastTree")
            modes = dict(path=str(aligner), gene_alignment_mode="retree2_maxiterate2_single_thread_anysymbol",
                         marker_alignment_mode="auto_single_thread_anysymbol")
            meta = dict(mafft_gene_strategy="retree2", cpu_budget=4, search_total_threads=4,
                        search_result_order="canonical", species_tree_mode="infer",
                        species_tree_rooting="min_variance", phylogeny_candidates="satellite_v2",
                        phylogeny_root_rule="species_overlap", phylogeny_pair_rule="positive_paralogy",
                        aligner=str(aligner), tree_builder=str(builder))
            tree = dict(tools=dict(aligner=modes, tree_builder=dict(path=str(builder))))
            hashes = {str(p):digest(p) for p in (aligner, builder)}
            verify_settings(dict(metadata=meta), tree, "protected", 4, hashes)
            with self.assertRaisesRegex(ValueError, "settings"):
                verify_settings(dict(metadata=meta), tree, "exact", 4, hashes)
            with self.assertRaisesRegex(ValueError, "effective"):
                check_alignment_policy({}, tree, "retree2")
            builder.write_text("changed")
            with self.assertRaisesRegex(ValueError, "tree builder"):
                verify_settings(dict(metadata=meta), tree, "protected", 4, hashes)
            modes["marker_alignment_mode"] = modes["gene_alignment_mode"]
            with self.assertRaisesRegex(ValueError, "marker"):
                check_alignment_policy(meta, tree, "retree2")

    def test_legacy_mode(self):
        check_alignment_policy({}, dict(tools=dict(aligner=dict(path="/mafft"))), "auto")
        modes = dict(path="/famsa", gene_alignment_mode="famsa_single_thread",
                     marker_alignment_mode="famsa_single_thread")
        check_alignment_policy(dict(mafft_gene_strategy="auto"), dict(tools=dict(aligner=modes)), "auto")

    def test_frozen_command_for_every_method(self):
        spec = dict(base="/baseline", new="/candidate", of="/of", python="/python",
                    famsa=None, gene_strategy="retree2")
        freeze = dict(spec=spec, identity=dict(builds={key: {key:"a"} for key in ("base","new","of")},
                                              files={"/python":"exe", "/of/bin/orthofinder":"exe"}))
        root = Path("/work")
        for method in METHODS:
            family = method.split("-")[0]
            exe = "/of/bin/orthofinder" if family == "of" else "/python"
            strategy = "retree2" if method == "new-phy" else "auto"
            cmd = command_for(method, root, exe, "mafft", gene_strategy=strategy)
            self.assertEqual("--mafft_gene_strategy" in cmd, method == "new-phy")
            meta = dict(method=method, gene_strategy=strategy, command=cmd, tools={exe:"exe"},
                        package=spec[family]+"/orthohmm", environment=dict(PYTHONPATH=spec[family]),
                        code={family:"a"})
            verify_frozen_run(root, meta, freeze)
            for field, bad in (("command", cmd+["--start", "search_res"]), ("code", {}),
                               ("tools", {exe:"different"}), ("gene_strategy","unknown")):
                with self.assertRaises(ValueError):
                    verify_frozen_run(root, {**meta, field:bad}, freeze)
            if family != "of":
                with self.assertRaisesRegex(ValueError, "prefix"):
                    verify_frozen_run(root, dict(meta, environment=dict(PYTHONPATH="/other")), freeze)
            if method != "new-phy":
                with self.assertRaises(ValueError):
                    command_for(method, root, exe, "mafft", gene_strategy="retree2")
        with self.assertRaises(ValueError):
            command_for("new-phy", root, "/python", "famsa", gene_strategy="retree2")
