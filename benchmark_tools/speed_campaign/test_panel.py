import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from panel_check import validate, of_times, family_files
from profile_cli import digest
from panel_run import METHODS, command_for, check_timing_settings
from panel_design import order, schedule, summarize, SIZES, recheck


def log(events):
    return "".join(f"2026-12-21 12:00:{i:02d} : {event}\n" for i, event in enumerate(events))


class PanelTest(unittest.TestCase):
    def test_effective_settings(self):
        metrics = self.root/"metrics.json"
        meta = dict(cpu_budget=32, search_total_threads=32, search_threads_per_worker=4,
                    search_workers=8, search_mode="builtin", search_result_order="canonical",
                    accuracy_profile="high_sensitivity", search_candidate_policy="single",
                    search_kmer_k=4, search_min_total_hits=4, search_max_candidates_per_query=100,
                    evalue_threshold=.0001, substitution_matrix="BLOSUM62", clustering="leiden",
                    cpm_resolution=.1, leiden_seed=4, profile_alignment_policy="off",
                    profile_projection_policy="legacy", profile_sequence_weighting="none",
                    singleton_tie_policy="first_hit")
        seq = dict(method="base-seq")
        check_timing_settings(self.root, dict(method="of-phy"))
        metrics.write_text(json.dumps(dict(metadata=meta)))
        check_timing_settings(self.root, seq)
        for key, value in (("search_workers", 4), ("search_mode", "external"),
                           ("search_result_order", "arrival"), ("search_max_candidates_per_query", 80)):
            metrics.write_text(json.dumps(dict(metadata={**meta, key: value})))
            with self.assertRaisesRegex(ValueError, key):
                check_timing_settings(self.root, seq)

        meta.update(phylogeny="reconcile", phylogeny_candidates="satellite_v2",
                    satellite_membership_rule="high_confidence_pair", species_tree=None,
                    species_tree_mode="infer", species_tree_rooting="min_variance",
                    phylogeny_root_rule="species_overlap", phylogeny_pair_rule="positive_paralogy",
                    gene_tree_support_mode="legacy", aligner="/mafft", tree_builder="/FastTree")
        metrics.write_text(json.dumps(dict(metadata=meta)))
        provenance = self.root/"out/orthohmm_phylogeny/provenance_manifest.json"
        provenance.parent.mkdir(parents=True)
        tree = dict(cpu_budget=32, mode="reconcile", species_tree_mode="infer",
                    species_tree_rooting="min_variance", root_duplication_rule="species_overlap",
                    species_tree_source="internally_inferred_from_orthohmm_single_copy_families",
                    pair_orthology_rule="positive_paralogy", gene_tree_support_mode="legacy",
                    tools=dict(aligner=dict(path="/mafft"), tree_builder=dict(path="/FastTree")))
        phy = dict(method="new-phy", tools={"/mafft": "a", "/FastTree": "b"})
        provenance.write_text(json.dumps(tree))
        check_timing_settings(self.root, phy)
        with self.assertRaisesRegex(ValueError, "aligner"):
            check_timing_settings(self.root, dict(phy, tools={"/FastTree": "b"}))
        provenance.write_text(json.dumps(dict(tree, species_tree_mode="supplied")))
        with self.assertRaisesRegex(ValueError, "species_tree_mode"):
            check_timing_settings(self.root, phy)

    def test_balanced_design(self):
        plan = schedule(3)
        self.assertEqual(len(plan), 54)
        self.assertEqual(schedule(6)[:54], plan)
        self.assertEqual(len({r["directory"] for r in plan}), len(plan))
        for size in SIZES:
            for method in METHODS:
                positions = [order(size, b).index(method) for b in range(6)]
                self.assertEqual(sorted(positions), list(range(6)))
                self.assertEqual(len(set(positions[:3])), 3)
                self.assertIn(sum(positions[:3]), (7, 8))

    def test_four_way_schedule_and_stability(self):
        plan = schedule(3, True)
        self.assertEqual(len(plan), 36)
        self.assertEqual(schedule(6, True)[:36], plan)
        methods = {"new-seq", "new-phy", "of-seq", "of-phy"}
        for size in SIZES:
            for block in range(3):
                self.assertEqual(set(order(size, block, True)), methods)
            for m in methods:
                self.assertEqual(len({order(size, b, True).index(m) for b in range(3)}), 3)
        rows = [dict(r, wall_s=2. if r["method"].startswith("of-") else 1.,
                     cpu_s=1., peak_anon_bytes=1, peak_rss_bytes=1, task_memory_peak_bytes=1,
                     other_busy_cores=2., busy_siblings=0., utilization=.5, partition="same",
                     baseline_differences=[]) for r in plan]
        rows[0].update(partition="different", baseline_differences=["partition"])
        result = summarize(rows, True)[4]
        self.assertEqual(result["contrasts"]["of-seq/new-seq"]["wall"]["median"], 2.)
        self.assertEqual(result["methods"]["new-seq"]["varying_outputs"], ["partition"])
        self.assertEqual(result["methods"]["new-seq"]["baseline_differences"][1], ["partition"])
        with self.assertRaisesRegex(ValueError, "Incomplete"):
            summarize(rows[1:], True)

    def test_within_block_ratios(self):
        rows = [dict(r, wall_s=20., cpu_s=1., peak_anon_bytes=6, peak_rss_bytes=8,
                     task_memory_peak_bytes=10, other_busy_cores=0., busy_siblings=0.,
                     utilization=.5, partition="p")
                for r in schedule(3) if r["size"] == 4]
        for r in rows:
            b = r["block"] - 1
            if r["method"].startswith("of-"):
                r["mcl"] = "different" if b == 0 and r["method"] == "of-phy" else "same"
            else:
                r["scientific_files"] = "different" if r["method"] == "new-seq" else "same"
            if r["method"] == "new-seq":
                r["wall_s"] = [4, 20, 10][b]
                r["peak_anon_bytes"] = 8
            if r["method"] == "of-phy":
                r["wall_s"] = [40, 10, 30][b]
                r["distinct_pairs"] = 80 + b
            if r["method"] == "new-phy":
                r["wall_s"] = 19.
                r["pairs"] = str(b)
        report = summarize(rows)[4]
        self.assertEqual(report["methods"]["of-phy"]["distinct_pairs"]["observations"], [80, 81, 82])
        self.assertFalse(report["methods"]["new-phy"]["consistent_outputs"])
        self.assertEqual(report["methods"]["new-phy"]["varying_outputs"], ["pairs"])
        self.assertTrue(report["methods"]["new-seq"]["consistent_outputs"])
        differences = report["mismatched_blocks"]
        self.assertEqual(differences["base-seq/new-seq"]["scientific_files"], [1, 2, 3])
        self.assertEqual(differences["base-seq/new-seq"]["partition"], [])
        self.assertEqual(differences["of-seq/of-phy"], {"mcl": [1]})
        ratios = report["contrasts"]
        self.assertEqual(ratios["of-phy/new-seq"]["wall"]["observations"], [10, .5, 3])
        self.assertTrue(ratios["of-phy/new-seq"]["need_three_more"])
        self.assertTrue(ratios["base-phy/new-phy"]["need_three_more"])
        self.assertTrue(ratios["base-seq/new-seq"]["check_memory"])
        for bad in (rows[:-1], rows + rows[:1], []):
            with self.assertRaises(ValueError):
                summarize(bad)

    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.input = self.root/"input"
        self.input.mkdir()
        (self.input/"A.faa").write_text(">x\nMKTA\n")
        (self.input/"B.faa").write_text(">y\nMKTY\n")
        self.base = self.root/"out/Results_today"
        self.work = self.base/"WorkingDirectory"
        self.work.mkdir(parents=True)
        (self.work/"SpeciesIDs.txt").write_text("0: A.faa\n1: B.faa\n")
        (self.work/"SequenceIDs.txt").write_text("0_0: x\n1_0: y\n")
        (self.work/"clusters_OrthoFinder_I1.2.txt_id_pairs.txt").write_text(
            "(mclmatrix\nbegin\n0 0_0 1_0 $\n)\n")
        self.groups = self.base/"Orthogroups/Orthogroups.txt"
        self.groups.parent.mkdir()
        self.groups.write_text("OG000: x y\n")
        self.events = ["Starting OrthoFinder v3.1.5", "Done all-versus-all sequence search",
                       "Ran MCL", "Done orthogroups"]
        (self.root/"native.log").write_text(log(self.events))

    def test_of_seq(self):
        result = validate(self.root, "of-seq")
        self.assertEqual(result["mcl"], result["partition"])
        self.assertEqual(result["genes"], 2)
        self.groups.write_text("OG000: x\nOG001: y\n")
        with self.assertRaisesRegex(ValueError, "pre-phylogenetic"):
            validate(self.root, "of-seq")
        self.groups.write_text("OG000: x\n")
        with self.assertRaisesRegex(ValueError, "universe"):
            validate(self.root, "of-seq")

    def test_reject_mislabeled_runs(self):
        with self.assertRaisesRegex(ValueError, "entered phylogenetic"):
            of_times(log(self.events + ["Starting MSA/Trees"]), False)
        with self.assertRaisesRegex(ValueError, "Missing"):
            validate(self.root, "of-phy")
        with self.assertRaisesRegex(ValueError, "Missing"):
            of_times(log(self.events[1:]), False)

    def test_of_phy_semantic_readback(self):
        (self.root/"native.log").write_text(log(self.events + [
            "Starting MSA/Trees", "Done MSA/Trees", "Starting STRIDE",
            "Starting reconciliation and orthologues", "Done writing files"]))
        (self.work/"N0.ids.tsv").write_text("N0\n")
        tree = self.base/"Species_Tree/SpeciesTree_rooted.txt"
        tree.parent.mkdir()
        tree.write_text("(A:1,B:1);")
        tables = self.base/"Orthologues"
        for a, b, x, y in (("A", "B", "x", "y"), ("B", "A", "y", "x")):
            path = tables/f"Orthologues_{a}"/f"{a}__v__{b}.tsv"
            path.parent.mkdir(parents=True)
            path.write_text(f"Orthogroup\t{a}\t{b}\nOG0\t{x}\t{y}\n")
            (tables/f"{a}.tsv").write_text("summary\n")
        first = validate(self.root, "of-phy")
        self.assertEqual(first["distinct_pairs"], 1)
        tree.write_text("(B:0.75,A:1);")
        (tables/"B.tsv").write_text("different summary\n")
        second = validate(self.root, "of-phy")
        for key in ("pair_set", "rooted_topology"):
            self.assertEqual(first[key], second[key])
        for key in ("tree", "pairs"):
            self.assertNotEqual(first[key], second[key])
        path.write_text("Orthogroup\tB\tA\n")
        with self.assertRaisesRegex(ValueError, "directions"):
            validate(self.root, "of-phy")
        path.unlink()
        with self.assertRaisesRegex(ValueError, "table inventory"):
            validate(self.root, "of-phy")
        tree.write_text("(A:0.3,C:1);")
        with self.assertRaisesRegex(ValueError, "taxa"):
            validate(self.root, "of-phy")

    def test_oh(self):
        (self.root/"metrics.json").write_text(json.dumps(dict(status="complete",
            metadata=dict(accuracy_profile="high_sensitivity"), stages=dict(search=dict(wall_s=20)))))
        (self.root/"out/orthohmm_orthogroups.txt").write_text("OG0: y x\n")
        work = self.root/"out/orthohmm_working_res"
        checkpoint = work/"high_sensitivity_checkpoint"
        checkpoint.mkdir(parents=True)
        for name in ("gene_names.txt", "gene_to_species.npy", "hit_queries.npy",
                     "hit_targets.npy", "hit_scores.npy"):
            (checkpoint/name).write_bytes(b"test")
        for name in ("orthohmm_edges.txt", "orthohmm_edges_clustered.txt"):
            (work/name).write_bytes(b"test")
        self.assertEqual(validate(self.root, "base-seq")["partition"],
                         validate(self.root, "of-seq")["partition"])
        expected = {p.name: digest(p) for p in self.input.iterdir()}
        receipt = validate(self.root, "base-seq")
        self.assertEqual(receipt["file_count"], 8)
        recheck(self.root, "base-seq", expected, receipt)
        (checkpoint/"hit_scores.npy").write_bytes(b"changed")
        with self.assertRaisesRegex(ValueError, "Output evidence"):
            recheck(self.root, "base-seq", expected, receipt)
        (self.input/"B.faa").write_text(">y\nMKTA\n")
        with self.assertRaisesRegex(ValueError, "Staged inputs"):
            recheck(self.root, "base-seq", expected, receipt)
        with self.assertRaisesRegex(ValueError, "wrong OrthoHMM"):
            validate(self.root, "new-phy")
        (self.root/"out/orthohmm_phylogeny").mkdir()
        with self.assertRaisesRegex(ValueError, "Unexpected phylogeny"):
            validate(self.root, "base-seq")

    def test_match_family_inventory(self):
        for folder in ("candidate_fastas", "alignments", "gene_trees"):
            (self.root/folder).mkdir()
        for folder in ("candidate_fastas", "alignments"):
            (self.root/folder/"F.faa").write_text(">x\nA\n")
        for suffix in ("raw", "reconciled", "rooted"):
            (self.root/"gene_trees"/f"F.{suffix}.nwk").write_text("(x);")
        self.assertEqual(len(family_files(self.root, 1, True)), 2)
        (self.root/"gene_trees/F.raw.nwk").rename(self.root/"gene_trees/G.raw.nwk")
        with self.assertRaisesRegex(ValueError, "Gene trees"):
            family_files(self.root, 1, True)
        (self.root/"alignments/F.faa").unlink()
        with self.assertRaisesRegex(ValueError, "Missing"):
            family_files(self.root, 1, False)

    def test_arguments(self):
        for method in METHODS:
            cmd = command_for(method, self.root, "exe", "mafft")
            self.assertIn("32", cmd)
            if method.startswith("of-"):
                self.assertEqual("-og" in cmd, method == "of-seq")
                self.assertEqual("--no-fix-files" in cmd, method == "of-seq")
            else:
                self.assertIn("high_sensitivity", cmd)
                self.assertEqual("--phylogeny" in cmd, method.endswith("-phy"))
                self.assertEqual("satellite_v2" in cmd, method.endswith("-phy"))
                self.assertNotIn("--start", cmd)
