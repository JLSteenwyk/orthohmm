from tempfile import TemporaryDirectory
from pathlib import Path
import unittest

import numpy as np

from test_ancestry_truth import constructed
from ancestry_execute import write_decisions
from ancestry_features import SETS
from ancestry_readback import expected,gather
from joint_groups import compare


class Readback(unittest.TestCase):
    def test_members(self):
        origin = np.array([0,0,1,1,1,2],np.int64)
        observed = np.array([1,1,1,0,0,9],np.int64)
        result = compare(origin,observed)
        self.assertEqual((result["fragmented"],result["mixed"]),(1,1))
        self.assertAlmostEqual(result["gene_p"],(2/3+2/3+1/3+1+1+1)/6)
        self.assertAlmostEqual(result["gene_r"],(1+1+1/3+2/3+2/3+1)/6)
        self.assertEqual(compare(origin,origin)["gene_f1"],1.)

    def test_grids(self):
        for mode in ("seq","phy"):
            obs = constructed(mode)
            d = obs.design
            obs.rates = dict(taxa=9,rate=.55,clustered=False)
            obs.case.origins.update(dict(zip(obs.names,[0,0,1,1,2,2,3,3,3])))
            if mode=="phy":
                d.guide = np.array([0]+list(range(9,16)),np.int32),np.arange(1,9,dtype=np.int32)
            x,y = d.tasks
            ideal = np.array([obs.case.origins[g] for g in obs.names])
            p = (ideal[x]==ideal[y]).astype(float)
            with TemporaryDirectory() as folder:
                root = Path(folder)
                scores = {m:p for m in SETS[mode]}
                rows = write_decisions(root,d,scores)
                profile = {r["policy"]:r for r in rows}
                values = list(gather(root,obs,profile,scores))
                self.assertEqual(len(values),len(expected(mode)))
                self.assertEqual(values[0]["d_f1"],0.)
                for row in values[1:]:
                    spec = expected(mode)[row["policy"]]
                    if spec["t"]+spec["b"]>1:
                        # In the large block, retaining g-h and h-i together
                        # requires g-i at the last split of the supplied guide.
                        collateral = int(mode=="phy" and spec["scope"]=="linked")
                        self.assertEqual(row["added_tp"],0)
                        self.assertEqual(row["added_fp"],collateral)
                        self.assertEqual(row["indirect_added_fp"],collateral)
                        self.assertGreater(row["d_precision"],0.)
                    else:
                        self.assertEqual(row["gene_f1"],1.)
                        self.assertGreater(row["d_recall"],0.)
                incomplete = dict(profile)
                incomplete.pop(rows[0]["policy"])
                with self.assertRaises(ValueError):
                    list(gather(root,obs,incomplete,scores))


if __name__=="__main__":
    unittest.main()
