import json
import os
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from alignment_screen import LIMIT, alternative_command, phy, screen, select
from orthohmm.phylogeny import PhylogenyConfig, validate_phylogeny_config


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

    def test_alternatives_preserve_noncanonical_inputs_via_mafft(self):
        tools = {"kalign": "kalign", "mafft": "mafft", "clustalo": "clustalo"}
        for name in ("kalign", "clustalo"):
            for sequence in ("ACDX", "a" * LIMIT, "Q" * (LIMIT+1), "AU", "A*", "BZ"):
                self.fasta.write_text(f">a\n{sequence}\n>b\nCD\n")
                cmd, n, longest = alternative_command(self.fasta, name, tools)
                self.assertEqual((n, longest), (len(sequence)+2, len(sequence)))
                self.assertEqual(cmd[0], name if sequence in ("ACDX", "a"*LIMIT) else "mafft")
        self.fasta.write_text(">a\n>b\nCD\n")
        with self.assertRaisesRegex(ValueError, "Empty"):
            alternative_command(self.fasta, "kalign", tools)

    def test_alternative_and_fallback_are_both_validated(self):
        mafft = self.path / "mafft"
        mafft.touch()
        alternative = self.path / "kalign"
        alternative.touch()
        self.fasta.write_text(">a\nAX\n>b\nCA\n")
        second = self.path / "b.faa"
        second.write_text(">a\nAU\n>b\nCA\n")
        out = self.path / "orthohmm_phylogeny"
        out.mkdir()
        (out/"reconciliation_summary.json").write_text(json.dumps(
            dict(reconciled_families=1, species_tree_families=1)))
        aligned = out/"output.faa"
        with patch("alignment_screen.shutil.which", return_value=str(mafft)), patch.object(phy, "_run_to_file"):
            with screen(False, self.path, "mafft", alternative=("kalign", str(alternative))):
                for source, binary in ((self.fasta, alternative), (second, mafft)):
                    cmd = phy._aligner_command(str(mafft.resolve()), source)
                    self.assertEqual(cmd[0], str(binary))
                    aligned.write_text(">a\nAC\n>b\nCA\n")
                    with self.assertRaisesRegex(ValueError, "residues changed"):
                        phy._run_to_file(cmd, aligned, "alignment")
                    aligned.write_text(source.read_text())
                    phy._run_to_file(cmd, aligned, "alignment")
                    with self.assertRaisesRegex(ValueError, "Repeated execution"):
                        phy._run_to_file(cmd, aligned, "alignment")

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

    def test_screen_rejects_production_override(self):
        with patch("alignment_screen.shutil.which", return_value=str(self.famsa)):
            with self.assertRaisesRegex(ValueError, "Conflicting production"):
                with screen(False, self.path, "mafft", fast_mafft=True):
                    phy._aligner_command("mafft", self.fasta, gene_strategy="retree2")
        self.assertEqual((self.path/"commands.jsonl").read_text(), "")

    def test_two_pass_policy_is_distinct_and_requires_checks(self):
        with self.assertRaisesRegex(ValueError, "Conflicting"):
            with screen(False, self.path, "mafft", retree_two=True, fast_mafft=True):
                self.fail("Conflicting methods allowed")
        with patch("alignment_screen.shutil.which", return_value=str(self.famsa)):
            with self.assertRaisesRegex(ValueError, "Missing alignment checks"):
                with screen(False, self.path, "mafft", retree_two=True):
                    cmd = phy._aligner_command("mafft", self.fasta, gene_strategy="auto")
                    self.assertEqual(cmd[3:7], ["--retree", "2", "--maxiterate", "2"])
        policy = json.loads((self.path/"policy.json").read_text())
        self.assertEqual(policy["policy"], "mafft_retree2_maxiterate2_v1")

    def test_validated_executable_resolves_symlinks(self):
        link = self.path/"mafft"
        link.symlink_to(self.famsa)
        with patch("alignment_screen.shutil.which", return_value=str(link)):
            config = validate_phylogeny_config(
                PhylogenyConfig(mode="reconcile", species_tree_mode="infer", aligner="mafft"),
                ["a.faa", "b.faa", "c.faa"])
            self.assertEqual(config.aligner, str(self.famsa.resolve()))
            with self.assertRaisesRegex(ValueError, "Missing alignment checks"):
                with screen(False, self.path, "mafft", fast_mafft=True):
                    with self.assertRaisesRegex(ValueError, "Changed executable"):
                        phy._aligner_command("/other/mafft", self.fasta)
                    cmd = phy._aligner_command(config.aligner, self.fasta)
                    self.assertEqual(cmd[:5], [str(link), "--thread", "1", "--retree", "1"])


@unittest.skipUnless(shutil.which("mafft") and shutil.which("FastTree"), "needs MAFFT and FastTree")
class PipelineSmoke(unittest.TestCase):
    def test_marker_and_multicopy_family(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            files = ["a.faa", "b.faa", "c.faa"]
            protein = "MAEWVEIYKSNPQLIFTVGRCALNKHDYQFES"
            for i, filename in enumerate(files):
                name = filename[0]
                seq = protein[:5+i] + "P" + protein[6+i:]
                rows = f">{name}1\n{seq}\n>{name}2\n{seq}G\n"
                if i == 0:
                    rows += f">a3\n{protein}RT\n"
                (root/filename).write_text(rows)
            config = PhylogenyConfig(mode="reconcile", species_tree_mode="infer",
                                     root_duplication_rule="species_overlap",
                                     pair_orthology_rule="positive_paralogy")
            policies = [dict(fast_mafft=True), dict(retree_two=True)]
            if os.environ.get("TEST_KALIGN"):
                policies.append(dict(alternative=("kalign", os.environ["TEST_KALIGN"])))
            for i, policy in enumerate(policies):
                with self.subTest(policy=policy):
                    out = root/str(i)
                    work = out/"orthohmm_working_res"
                    work.mkdir(parents=True)
                    (work/"orthohmm_edges_clustered.txt").write_text("a1 b1 c1\na2 a3 b2 c2\n")
                    with screen(False, out, "mafft", **policy):
                        result = phy.run_phylogeny_stage(str(root), str(out), files, config, cpu=1)
                    self.assertEqual(result.species_tree_families, 1)
                    self.assertEqual(result.reconciled_families, 1)
                    self.assertGreater(result.ortholog_pairs, 0)
                    self.assertEqual(len((out/"commands.jsonl").read_text().splitlines()), 2)
