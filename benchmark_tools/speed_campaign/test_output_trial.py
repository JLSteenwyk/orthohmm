from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from output_trial import families


class FamilyOrder(unittest.TestCase):
    def test_lookup_and_partition(self):
        with TemporaryDirectory() as temp:
            folder = Path(temp)
            path = folder/"orthohmm_root_hogs.tsv"
            path.write_text("root_hog\tsource_family\tgenes\n0\tf2\ta,z\n1\tf1\tb\n2\tf2\td\n")
            self.assertEqual(families(folder), {"a":"f2", "z":"f2", "b":"f1", "d":"f2"})
            path.write_text(path.read_text()+"3\tf1\ta\n")
            with self.assertRaises(ValueError):
                families(folder)
