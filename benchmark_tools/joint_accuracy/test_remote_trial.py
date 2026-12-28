import unittest
from tempfile import TemporaryDirectory
from pathlib import Path
import numpy as np

from test_ancestry_truth import constructed
from remote_dense import SETS
from remote_predict import generate,policies
from remote_readback import gather
from remote_fit import models


class Projection(unittest.TestCase):
    def test_targets(self):
        for mode in ("seq","phy"):
            obs = constructed(mode)
            obs.rates = dict(taxa=9,clustered=False,rate=.7)
            obs.case.origins.update(dict(zip(obs.names,[0,0,1,1,2,2,3,3,3])))
            d = obs.design
            if mode=="phy":
                d.guide = np.array([0]+list(range(9,16)),np.int32),np.arange(1,9,dtype=np.int32)
            x,y = d.tasks
            ideal = np.array([obs.case.origins[g] for g in obs.names])
            obs.founder = ideal[x]==ideal[y]
            a = models.sample(obs)
            self.assertEqual(a.label.sum(),6 if mode=="seq" else 5)
            self.assertEqual(len(policies(mode)),21)
            self.assertGreater(SETS[mode]["augmented"],SETS[mode]["sparse"])
            scores = {"sparse":d.called.astype(float),"augmented":obs.founder.astype(float)}
            with TemporaryDirectory() as td:
                root = Path(td)
                profile = {r["policy"]:r for r in generate(root,d,scores)}
                rows = list(gather(root,obs,profile,scores))
                self.assertEqual(len(rows),21)
                for row in rows:
                    if row["policy"].startswith("sparse"):
                        self.assertEqual(row["edits"],0)
                        self.assertEqual(row["d_f1"],0.)
                    if row["policy"]=="augmented_linked_t50_b00":
                        self.assertEqual(row["gene_f1"],1.)
                        self.assertGreater(row["d_recall"],0.)
                with self.assertRaises(ValueError):
                    generate(root,d,{"only":scores["sparse"]})


if __name__=="__main__":
    unittest.main()
