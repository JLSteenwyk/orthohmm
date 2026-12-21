import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from alignment_pilot import challenger_orders, command, longest_members, sample, slow_families, validate


class AlignmentChecks(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)

    def test_size_midpoints_and_balanced_counts(self):
        for i in reversed(range(12)):
            (self.root / f"Family{i:02}.faa").write_bytes(b"A" * i)
        self.assertEqual([p.stat().st_size for p in sample(self.root, 6)],
                         [1, 3, 5, 7, 9, 11])
        for n in (0, 4, 7, 18):
            with self.assertRaises(ValueError):
                sample(self.root, n)

    def test_allow_reorder_but_not_missing_or_changed_residues(self):
        path = self.root / "ali"
        original = {"A": "LK", "B": "G"}
        path.write_text(">B\ng-\n>A\nlk\n")
        self.assertEqual(validate(original, path), 2)
        for bad in (">A\nLK\n", ">A\nLK\n>B\nA-\n", ">A\nLK\n>B\nG\n"):
            path.write_text(bad)
            with self.assertRaises(ValueError):
                validate(original, path)

    def test_select_slowest_across_workers_once(self):
        def event(name, seconds, stage="alignment"):
            return json.dumps(dict(family=name, seconds=seconds, stage=stage)) + "\n"
        (self.root / "a.jsonl").write_text(event("C", 2) + event("A", 4))
        (self.root / "b.jsonl").write_text(event("B", 2) + event("C", 8, "tree"))
        self.assertEqual(slow_families(self.root, 2), (["A", "B"], dict(A=4, B=2, C=2)))
        for count in (0, 1, 3, 4):
            with self.assertRaises(ValueError):
                slow_families(self.root, count)
        (self.root / "c.jsonl").write_text(event("A", 4))
        with self.assertRaisesRegex(ValueError, "Multiple"):
            slow_families(self.root, 2)

    def test_commands(self):
        tools = {"mafft": "mafft", "famsa": "famsa"}
        self.assertIn("--auto", command("mafft", tools, self.root))
        self.assertNotIn("--auto", command("fast_mafft", tools, self.root))
        for name, options in (("local_two", ["--localpair"]), ("retree_two", ["--retree", "2"])):
            self.assertEqual(command(name, tools, self.root),
                             ["mafft", "--thread", "1", *options, "--maxiterate", "2",
                              "--anysymbol", str(self.root)])
        self.assertEqual(command("famsa", tools, self.root),
                         ["famsa", "-t", "1", str(self.root), "STDOUT"])
        self.assertEqual(command("unrefined", tools, self.root),
                         ["famsa", "-t", "1", "-refine_mode", "off", str(self.root), "STDOUT"])
        with self.assertRaises(ValueError):
            command("unknown", tools, self.root)

    def test_alternative_aligners_emit_protein_fasta_on_one_thread(self):
        tools = {"clustalo": "omega", "kalign": "kalign3"}
        self.assertEqual(command("kalign", tools, self.root),
                         ["kalign3", "-i", str(self.root), "--type", "protein", "--nthreads",
                          "1", "--format", "fasta", "--quiet"])
        self.assertEqual(command("clustalo", tools, self.root),
                         ["omega", "-i", str(self.root), "--seqtype=Protein",
                          "--threads=1", "--outfmt=fasta"])

    def test_longest_member_sample(self):
        for name, data in (("C", "AAA\nAA"), ("B", "AAAAA"), ("A", "AAA\n>b\nAAA")):
            (self.root/f"Family{name}.faa").write_text(">a\n"+data+"\n")
        self.assertEqual([p.stem for p in longest_members(self.root, 2)], ["FamilyB", "FamilyC"])
        for n in (0, 1, 3, 4):
            with self.assertRaises(ValueError):
                longest_members(self.root, n)

    def test_tail_balances_challengers_and_never_bypasses_fallback(self):
        tools = {"mafft": "mafft", "kalign": "kalign"}
        paths = [self.root/f"{i}.faa" for i in range(6)]
        for path in paths:
            path.write_text(">a\nMCL\n>b\nAGX\n")
        orders = challenger_orders(paths, tools)
        self.assertEqual(len(set(orders)), 6)
        for order in orders:
            self.assertEqual(order[0], "mafft")
            self.assertEqual(set(order[1:]), {"fast_mafft", "retree_two", "kalign"})
        with self.assertRaisesRegex(ValueError, "six"):
            challenger_orders(paths[:4], tools)
        paths[0].write_text(">a\nMCL*\n>b\nAGX\n")
        with self.assertRaisesRegex(ValueError, "fallback"):
            challenger_orders(paths, tools)
