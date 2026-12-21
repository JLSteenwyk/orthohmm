import copy
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from pssm_trial import compare, get_background_freqs, get_matrix, load_reference, run, select, msa_profile


class ProfileTrialChecks(unittest.TestCase):
    def test_reference_uses_its_own_alignment_code(self):
        reference = load_reference(Path(msa_profile.__file__))
        self.assertIsNot(reference.center_star_msa, msa_profile.center_star_msa)
        self.assertEqual(reference.center_star_msa.__module__, "_reference_search.msa_center_star")

    def test_reproducible_size_sample(self):
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            for i in range(6):
                (folder/f"Family{i}.faa").write_bytes(b"A"*i)
            self.assertEqual([p.stat().st_size for p in select(folder, 3)], [1, 3, 5])
            with self.assertRaises(ValueError):
                select(folder, 7)

    def test_complete_profile_identity(self):
        data = {"A": "ACDEFG", "B": "ACDEFA", "C": "ACDEFC"}
        result, times = run(msa_profile, data, get_matrix("BLOSUM62"), get_background_freqs("BLOSUM62"))
        self.assertEqual(set(times), {"build", "pssm", "msa", "encode"})
        other = copy.deepcopy(result)
        compare(result, other)
        other.match_emissions[0, 0] += 1
        with self.assertRaises(AssertionError):
            compare(result, other)
        other = copy.deepcopy(result)
        other.member_ids.reverse()
        with self.assertRaises(ValueError):
            compare(result, other)
