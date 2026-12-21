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
