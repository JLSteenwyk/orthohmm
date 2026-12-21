import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from alignment_screen import LIMIT, phy, screen, select


class PolicyTests(unittest.TestCase):
    def setUp(self):
        root = TemporaryDirectory()
        self.addCleanup(root.cleanup)
        self.path = Path(root.name)
        self.fasta = self.path / "a.faa"
        self.fasta.write_text(">a\n"+"A"*LIMIT+"\n>b\nCCC\n")
        self.famsa = self.path/"famsa"
        self.famsa.touch()

    def test_cutoff_uses_maximum_not_sum(self):
        cmd, total, longest = select(self.fasta, "famsa", "mafft")
        self.assertEqual(cmd, ["famsa","-t","1","-refine_mode","off",str(self.fasta),"STDOUT"])
        self.assertEqual((total,longest), (LIMIT+3,LIMIT))
        self.fasta.write_text(">a\n"+"A"*LIMIT+"\nA\n")
        cmd, _, _ = select(self.fasta, "famsa", "mafft")
        self.assertEqual(cmd, ["mafft","--thread","1","--auto","--anysymbol",str(self.fasta)])

    def test_scoped_log_and_no_reuse(self):
        old = phy._aligner_command
        with patch("alignment_screen.shutil.which", return_value=str(self.famsa)):
            with self.assertRaisesRegex(ValueError, "Repeated"):
                with screen(True, self.path, str(self.famsa)):
                    for _ in range(2):
                        phy._aligner_command(str(self.famsa), self.fasta)
        self.assertIs(old, phy._aligner_command)
        self.assertEqual(json.loads((self.path/"commands.jsonl").read_text())["longest"], LIMIT)
        with screen(False, self.path, "mafft"):
            self.assertIs(old, phy._aligner_command)

    def test_fast_mafft_validates_every_alignment(self):
        self.fasta.write_text(">a\nAa\n>b\nC\n")
        mafft = self.path / "mafft"
        mafft.touch()
        out = self.path / "orthohmm_phylogeny"
        out.mkdir()
        (out / "reconciliation_summary.json").write_text(json.dumps(
            dict(reconciled_families=1, species_tree_families=0)))
        output = out / "aligned.fa"
        with patch("alignment_screen.shutil.which", return_value=str(mafft)), \
                patch.object(phy, "_run_to_file"):
            with screen(False, self.path, "mafft", fast_mafft=True):
                cmd = phy._aligner_command("mafft", self.fasta)
                self.assertEqual(cmd, [str(mafft), "--thread", "1", "--retree", "1",
                                       "--maxiterate", "0", "--anysymbol", str(self.fasta)])
                for invalid in (">a\nAA\n", ">a\nAX\n>b\nC-\n"):
                    output.write_text(invalid)
                    with self.assertRaises(ValueError):
                        phy._run_to_file(cmd, output, "alignment")
                output.write_text(">b\nC-\n>a\nAA\n")
                phy._run_to_file(cmd, output, "alignment")

    def test_fast_mafft_cannot_skip_validation(self):
        with patch("alignment_screen.shutil.which", return_value=str(self.famsa)):
            with self.assertRaisesRegex(ValueError, "Missing alignment checks"):
                with screen(False, self.path, "mafft", fast_mafft=True):
                    phy._aligner_command("mafft", self.fasta)

    def test_two_pass_policy_is_distinct_and_requires_checks(self):
        with self.assertRaisesRegex(ValueError, "Conflicting"):
            with screen(False, self.path, "mafft", retree_two=True, fast_mafft=True):
                self.fail("Conflicting methods allowed")
        with patch("alignment_screen.shutil.which", return_value=str(self.famsa)):
            with self.assertRaisesRegex(ValueError, "Missing alignment checks"):
                with screen(False, self.path, "mafft", retree_two=True):
                    cmd = phy._aligner_command("mafft", self.fasta)
                    self.assertEqual(cmd[3:7], ["--retree", "2", "--maxiterate", "2"])
        policy = json.loads((self.path/"policy.json").read_text())
        self.assertEqual(policy["policy"], "mafft_retree2_maxiterate2_v1")
