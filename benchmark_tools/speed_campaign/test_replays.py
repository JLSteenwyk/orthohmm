import json
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from replay_orthobench import check_result
from audit_family_replay import check_policy, digest, POLICIES, tree_hashes
from schedule_replay import Task, lengths, schedules, simulate


class ReplayChecks(unittest.TestCase):
    def test_checkpoint_identity_and_tree_digests(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            for name in ("candidate_fastas", "checkpoints", "gene_trees"):
                (root/name).mkdir()
            (root/"candidate_fastas/F.faa").touch()
            candidate = dict(F=("a","b"))
            data = dict(family_id="F", status="complete", genes=["a","b"], species_tree_sha256="tree")
            for suffix, key in (("raw", "raw"), ("rooted", "rooted"), ("reconciled", "annotated")):
                tree = root/"gene_trees"/f"F.{suffix}.nwk"
                tree.write_text(suffix)
                data[key+"_tree_sha256"] = digest(tree)
            checkpoint = root/"checkpoints/F.json"
            with self.assertRaisesRegex(ValueError, "Missing"):
                tree_hashes(root, candidate, "tree")
            checkpoint.write_text(json.dumps(data))
            self.assertEqual(len(tree_hashes(root, candidate, "tree")), 64)
            for families, species in ((dict(F=("b","a")), "tree"), (candidate, "different")):
                with self.assertRaisesRegex(ValueError, "identity"):
                    tree_hashes(root, families, species)
            tree.write_text("changed")
            with self.assertRaisesRegex(ValueError, "Tree changed"):
                tree_hashes(root, candidate, "tree")

    def test_logged_relative_commands_for_both_roles(self):
        with TemporaryDirectory(dir=".") as tmp:
            out = Path(tmp).relative_to(Path.cwd()) if Path(tmp).is_absolute() else Path(tmp)
            tools = {"/bin/mafft":"hash"}
            manifest = dict(screen="s", tools=tools)
            policy = dict(policy=POLICIES["retree_two"], programs=tools, source="s")
            (out/"policy.json").write_text(json.dumps(policy))
            with self.assertRaisesRegex(ValueError, "overrides"):
                check_policy(out, "exact", manifest)
            with self.assertRaisesRegex(ValueError, "Unexpected policy"):
                check_policy(out, "fast_mafft", manifest)
            rows = []
            base = out/"orthohmm_phylogeny"
            for d in (base, base/"species_tree_inference"):
                path = d/"candidate_fastas"/"F.faa"
                path.parent.mkdir(parents=True)
                path.touch()
                cmd = ["/bin/mafft","--thread","1","--retree","2","--maxiterate","2",
                       "--anysymbol",str(path)]
                rows.append(json.dumps(dict(path=str(path),command=cmd))+"\n")
            log = out/"commands.jsonl"
            log.write_text("".join(rows))
            self.assertEqual(check_policy(out.absolute(), "retree_two", manifest)["fallbacks"], 0)
            log.write_text(rows[0])
            with self.assertRaisesRegex(ValueError, "Missing"):
                check_policy(out, "retree_two", manifest)

    def test_longest_member_is_not_total_residues(self):
        with TemporaryDirectory() as folder:
            path = Path(folder)/"a.faa"
            path.write_text(">a\nAAA\n>b\nCC\nCCC\n")
            self.assertEqual(lengths(path), (8, 5))
            path.write_text(">a\n>b\nCC\n")
            with self.assertRaises(ValueError):
                lengths(path)
        a = Task("a", 8, 1, 0, 5)
        b = Task("b", 7, 1, 0, 6)
        c = Task("c", 8, 1, 0, 6)
        self.assertEqual(dict(schedules([a,b,c]))["longest1"], [b,a,c])

    def test_no_restarts_or_subsets(self):
        ref = dict(checkpoint_hits=0, species_tree_checkpoint_hit=False,
                   candidate_families=40, reconciled_families=16, species_tree_families=5)
        check_result(ref.copy(), ref)
        with self.assertRaisesRegex(ValueError, "restart"):
            check_result(dict(ref, remapped_checkpoint_hits=1), ref)
        for key in ref:
            with self.subTest(key=key), self.assertRaises(ValueError):
                check_result(dict(ref, **{key: 1}), ref)

    def test_worker_budget_and_ties(self):
        items = [Task(str(i), i+1, t, 0) for i, t in enumerate((1, 1, 3, 2))]
        self.assertEqual(simulate(items, 2), dict(wall=4, concurrent_residues=7))
        self.assertEqual(simulate(items, 1), dict(wall=7, concurrent_residues=4))
        with self.assertRaises(ValueError):
            simulate(items, 0)

    def test_schedules_do_not_drop_or_duplicate_jobs(self):
        for count in (1, 2, 8, 17, 48, 433):
            items = [Task(str(i), i % 10 + 1, float(i+1), 0) for i in range(count)]
            for name, ordered in schedules(items):
                with self.subTest(count=count, order=name):
                    self.assertCountEqual(ordered, items)
