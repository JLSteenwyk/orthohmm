import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
from scipy.special import expit

import freeze_development as f


class DeploymentTests(unittest.TestCase):
    def test_models(self):
        for mode in f.registry.MODES:
            for stage in f.registry.STAGES:
                for name,recipe in f.registry.plan(stage,mode).items():
                    cand = dict(mode=mode,stage=stage,policy=name,**recipe)
                    if name=="R138" or (stage=="J010" and mode=="phy" and recipe["method"]!="tree"):
                        with self.assertRaises(ValueError):
                            f.recipe(cand)
                    else:
                        fields,_,_ = f.recipe(cand)
                        self.assertEqual(len(fields),len(set(fields)))
                    with self.assertRaises(ValueError):
                        f.recipe(dict(cand,dataset="V"))

    def test_codec(self):
        rng = np.random.default_rng(410421)
        x = rng.normal(size=(3012,9)).astype(np.float32)
        y = x[:,2]+x[:,3]+rng.normal(size=len(x))>.3
        with TemporaryDirectory() as td:
            path = Path(td)/"unit.npz"
            r = f.refit(path,x,y,np.ones(len(x)),7)
            self.assertEqual(r["trees"],90)
            with np.load(path,allow_pickle=False) as a:
                arrays = dict(a)
            np.testing.assert_array_equal(f.tables.score(arrays,x,7),f.codec.score(x,arrays))
            self.assertFalse(f.tables.score(arrays,x[:0],7).size)
            x[22,6] = np.nan
            with self.assertRaises(ValueError):
                f.tables.score(arrays,x,7)

    def test_threshold_and_malformed(self):
        d = dict(intercept=np.array([.01]),sizes=np.array([3]),feature_idx=np.array([0,0,0]),
                 num_threshold=np.array([.5,0.,0.]),left=np.array([1,0,0]),
                 right=np.array([2,0,0]),is_leaf=np.array([0,1,1]),value=np.array([0.,-1.,2.]))
        x = np.array([[.5],[np.nextafter(.5,1.)]])
        np.testing.assert_array_equal(f.tables.score(d,x,1),expit([-.99,2.01]))
        for key,val in (("left",[0,0,0]),("right",[4,0,0]),("feature_idx",[1,0,0]),
                        ("value",[np.nan,1.,1.]),("is_leaf",[1,1,1]),("sizes",[1,1])):
            with self.assertRaises(ValueError):
                f.tables.score(dict(d,**{key:np.array(val)}),x,1)
