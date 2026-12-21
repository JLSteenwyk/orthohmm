import gzip
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from benchmark_tools.prepare_ob_candidate_neighborhood import record
from qfo_coverage import (METRICS, assess, coverage, digest, read_sample, read_scores,
                          submission, verify_conversion)


class CoverageTest(unittest.TestCase):
    def test_conversion_checks_content_not_just_count(self):
        with TemporaryDirectory() as tmp:
            native, pairs = Path(tmp)/"native", Path(tmp)/"submission"
            header = "gene_a\tspecies_a\tgene_b\tspecies_b\n"
            native.write_text(header+"sp|Z|Z_ONE\tone\ttr|A|A_TWO\ttwo\n")
            pairs.write_text("A\tZ\n")
            row = dict(filtered_pairs=record(pairs), retained_pairs=1)
            verify_conversion(native, row)
            native.write_text(header+"B\tone\tZ\ttwo\n")
            with self.assertRaisesRegex(ValueError, "conversion"):
                verify_conversion(native, row)
            native.write_text(header+"A\tone\tZ\tone\n")
            with self.assertRaisesRegex(ValueError, "cross-species"):
                verify_conversion(native, row)

    def test_submission_lookup(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp)/"pairs.tsv"
            wanted = {("A", "B"), ("A", "C")}
            path.write_text("B\tA\nD\tC\n")
            self.assertEqual(submission(path, wanted, 2), {("A", "B")})
            with self.assertRaisesRegex(ValueError, "count"):
                submission(path, wanted, 3)
            path.write_text("A\tB\nB\tA\n")
            with self.assertRaisesRegex(ValueError, "Repeated"):
                submission(path, wanted, 2)
            path.write_text("A\tA\n")
            with self.assertRaisesRegex(ValueError, "Invalid"):
                submission(path, wanted, 1)

    def test_scored_outside_submission(self):
        with self.assertRaisesRegex(ValueError, "absent"):
            coverage({("A", "B"): .3}, {}, set(), {("A", "B")})

    def test_submitted_without_score_is_not_prediction_loss(self):
        with TemporaryDirectory() as tmp:
            def fixture(label, pairs, lines):
                root = Path(tmp)/label
                root.mkdir()
                path = root/"submitted.tsv"
                path.write_text(pairs)
                evidence = dict(submitted=3, pairs=record(path), functional={})
                raw, scores = {}, {}
                for name in METRICS:
                    dest = root/(name+".gz")
                    with gzip.open(dest, "wt") as stream:
                        if name == "FAS":
                            stream.write("Acc1\tAcc2\tFAS\n")
                        else:
                            stream.write(f"# {name} Similarities between orthologs from fixture\n"
                                         "# Computing timestamp: now\n"
                                         f"# Protein ID 1<tab>Protein ID 2<tab>{name} Similarity\n")
                        stream.write(lines)
                    scores[name] = read_sample(dest) if name == "FAS" else read_scores(dest, name)
                    evidence["functional"][name] = dict(raw_sha256=digest(dest), scored_pairs=2)
                    raw[name] = dest
                return evidence, raw, scores
            left = fixture("a", "A\tB\nC\tA\nE\tF\n", "A\tB\t0.400000\nA\tC\t0.800000\n")
            right = fixture("b", "A\tB\nA\tC\nA\tD\n", "A\tB\t0.400000\nA\tD\t0.200000\n")
            results = assess(left, right)["results"]
            for name in METRICS:
                counts = results[name]["coverage"]
                self.assertEqual(counts["both_scored"], 1)
                self.assertEqual(counts["left"]["submitted_by_both_scored_only_here"], 1)
                self.assertEqual(counts["left"]["submitted_by_this_arm_only"], 0)
                self.assertEqual(counts["right"]["submitted_by_this_arm_only"], 1)
                self.assertEqual(results[name]["overlap"]["shared_conditional_mean_difference"], 0)
            right[0]["functional"]["EC"]["scored_pairs"] = 5
            with self.assertRaisesRegex(ValueError, "inventory"):
                assess(left, right)
