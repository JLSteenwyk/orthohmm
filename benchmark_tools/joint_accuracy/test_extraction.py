import tempfile
from pathlib import Path
import unittest
import numpy as np

from test_witness import example
from witness_extract import driver, from_output
from witness_features import FIELDS
from joint_evidence import finish,verify


class ExportTests(unittest.TestCase):
    def test_fields(self):
        obs = example()
        result,record = from_output(obs)
        self.assertEqual(record["protected"],2)
        self.assertEqual(record["in_edges"],92)
        self.assertEqual(record["out_edges"],1)
        self.assertEqual(result["z"].shape,(93,len(FIELDS)))
        self.assertNotIn("names",result)
        # Relabeling all accessions cannot alter the feature matrix.
        obs.names = obs.names[::-1]
        other = from_output(obs)[0]
        for key in result:
            np.testing.assert_array_equal(result[key],other[key])

    def test_receipt(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d)
            np.save(p/"data.npy",np.arange(5))
            finish(p,{},{"source":"example"},driver(),key="example")
            self.assertEqual(verify(p)["key"],"example")
            np.save(p/"data.npy",np.arange(3))
            with self.assertRaisesRegex(ValueError,"Modified"):
                verify(p)


if __name__=="__main__":
    unittest.main()
