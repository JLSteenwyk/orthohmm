import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from replay_orthobench import check_result
from schedule_replay import Task, lengths, schedules, simulate


class ReplayChecks(unittest.TestCase):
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
