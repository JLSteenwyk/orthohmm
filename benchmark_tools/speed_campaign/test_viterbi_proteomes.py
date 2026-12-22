from unittest import TestCase
from unittest.mock import patch

import numpy as np

from orthohmm.accuracy import resolve_accuracy_profile
from orthohmm.search import engine
from kernel_trial import compile_kernel
from prefilter_trial import FILTER_OPTIONS
from viterbi_proteomes import assemble, SpeciesSequences


class TestAssembly(TestCase):
    @patch("kernel_trial.digest", return_value="hash")
    @patch("kernel_trial.ctypes.CDLL")
    @patch("kernel_trial.subprocess.run")
    def test_restricted_target_checks_width(self, run, load, digest):
        width = load.return_value.hmm_multipair_width
        for lanes in (8, 16):
            width.return_value = lanes
            _, metadata = compile_kernel("test.c", "test.so", [], arch="x86-64-v3")
            self.assertEqual(metadata["width"], lanes)
        self.assertIn("-march=x86-64-v3", run.call_args.args[0])
        self.assertNotIn("-march=native", run.call_args.args[0])
        for lanes in (1, 32, 64):
            width.return_value = lanes
            with self.assertRaisesRegex(RuntimeError, "AVX2 trial"):
                compile_kernel("test.c", "test.so", [], arch="x86-64-v3")
        del load.return_value.hmm_multipair_width
        with self.assertRaisesRegex(RuntimeError, "AVX2 trial"):
            compile_kernel("test.c", "test.so", [], arch="x86-64-v3")
        # Original native sources predate width reporting.
        _, metadata = compile_kernel("old.c", "test.so", [])
        self.assertNotIn("width", metadata)

    def test_initial_settings_match_production_engine(self):
        profile = resolve_accuracy_profile("high_sensitivity")
        query = SpeciesSequences("q", ["a"], np.arange(6, dtype=np.uint8),
                                 np.array([0]), np.array([6]))
        empty = np.empty(0, dtype=np.int32), np.array([0, 0])
        with patch.object(engine, "prepare_kmer_index"), \
                patch.object(engine, "prefilter_candidates", return_value=empty) as call:
            engine.search_species_pair_indexed(
                query, query, "BLOSUM62", kmer_k=profile.kmer_k,
                max_candidates_per_query=profile.max_candidates_per_query)
        settings = call.call_args.kwargs
        self.assertEqual({k: settings[k] for k in FILTER_OPTIONS}, FILTER_OPTIONS)
        self.assertFalse(settings["use_reduced_alphabet"])

    def test_order_per_query_and_all_candidates(self):
        query = SpeciesSequences("q", ["a", "b"], np.arange(7, dtype=np.uint8),
                                 np.array([0, 4]), np.array([4, 3]))
        target = SpeciesSequences("t", ["x", "y", "z"], np.arange(9, dtype=np.uint8),
                                  np.array([0, 5, 7]), np.array([5, 2, 2]))
        hits = np.array([0, 2, 1, 0, 1], dtype=np.int32)
        with patch("viterbi_proteomes.prefilter_candidates",
                   return_value=(hits, np.array([0, 3, 5]))) as call:
            data = assemble(query, target)
        self.assertEqual({k: call.call_args.kwargs[k] for k in FILTER_OPTIONS}, FILTER_OPTIONS)
        np.testing.assert_array_equal(data[-1], [[0, 2], [0, 1], [0, 0], [1, 1], [1, 0]])
        np.testing.assert_array_equal(data[3], query.offsets)
        with patch("viterbi_proteomes.prefilter_candidates", return_value=([], [])):
            with self.assertRaises(ValueError):
                assemble(query, target)
