import unittest

from schedule_replay import Task, external_tasks


class ExternalWork(unittest.TestCase):
    def setUp(self):
        self.items = [Task("F", 200, 300, 5, 100)]
        self.rows = [dict(stage="alignment", family="F", seconds=5),
                     dict(stage="species-tree family alignment", family="F", seconds=12),
                     dict(stage="gene-tree inference", family="F.raw", seconds=2)]
        self.expected = {r["stage"]:dict(calls=1, seconds=r["seconds"]) for r in self.rows}

    def test_excludes_markers_and_queued_time(self):
        out = external_tasks(self.items, self.rows, self.expected)
        self.assertEqual(out, [Task("F", 200, 7, 5, 100)])
        self.assertEqual(self.items[0].seconds, 300)

    def test_rejects_incomplete_or_invalid(self):
        for records in (self.rows[:-1], self.rows + self.rows):
            with self.assertRaises(ValueError):
                external_tasks(self.items, records, self.expected)
        for change in (dict(seconds=0), dict(seconds=float("nan")), dict(seconds=3),
                       dict(family="F"), dict(family="G.raw")):
            with self.assertRaises(ValueError):
                external_tasks(self.items, self.rows[:-1]+[{**self.rows[-1], **change}], self.expected)
