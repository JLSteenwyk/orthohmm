import unittest
from mafft_launch_trial import eligible


class TestLaunchTrial(unittest.TestCase):
    def test_first_branch_only(self):
        data = b">g0001\nMK\nXY\n"
        self.assertTrue(eligible(data * 3))
        self.assertTrue(eligible(data * 99))
        for bad in (data * 2, data * 100, data * 3 + b"-",
                    data * 3 + b"A" * 2996, data * 3 + b">bad\nM\n",
                    data * 3 + b">g9\n", data * 3 + b"\r"):
            self.assertFalse(eligible(bad))
