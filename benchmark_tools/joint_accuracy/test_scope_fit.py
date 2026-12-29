import unittest
from dataclasses import replace
from pathlib import Path
import tempfile

import numpy as np

import scope_fit as f


class Fit(unittest.TestCase):
    def setUp(self):
        self.keys = ("D0","U2")
        rng = np.random.default_rng(625)
        self.data = []
        for k in self.keys:
            for i,v in enumerate(f.cases.views(k)):
                n = 0 if i==1 else (30 if i==0 else 10)
                z = rng.normal(size=(n,len(f.evidence.FIELDS["seq"])))
                self.data.append(f.Item(k,v,z,z[:,0]>0,1+np.arange(n)%4))

    def test_weights(self):
        self.assertIn("scope_fit.py",f.driver())
        for how in f.WEIGHTS:
            _,y,w = f.training(self.data,self.keys,how)
            self.assertEqual(len(y),80)
            for a,b in [(0,30),(30,40),(40,50)]:
                self.assertAlmostEqual(w[a:b].sum(),40/3)
            self.assertAlmostEqual(w[50:].sum(),40)
            self.assertAlmostEqual(w[3]/w[0],2. if how=="sqrt" else 1.)

    def test_invalid(self):
        with self.assertRaises(ValueError):
            f.training(self.data,self.keys,"raw")
        for panel in (self.data[::-1],self.data[1:],self.data[:-1]+[replace(self.data[1],key="U2",view="stress")],
                      [replace(x,y=np.ones_like(x.y)) for x in self.data]):
            with self.assertRaises(ValueError):
                f.training(panel,self.keys,"equal")

    def test_replay(self):
        with tempfile.TemporaryDirectory() as tmp, f.threadpool_limits(limits=1):
            model,numeric,prior = f.learn(Path(tmp),"seq","equal",self.data,self.keys)
            self.assertEqual(model.n_iter_,60)
            self.assertEqual(prior["n"],80)
            for r in self.data:
                p = f.predict(r,model,numeric)
                stats = list(f.diagnostics(r,p,prior["prior"]))
                self.assertEqual(stats[0]["n"],len(r.y))
                for k in ("n","clean","predicted","sse","sse_prevalence","sse_abstain","links"):
                    self.assertAlmostEqual(stats[0][k],sum(z[k] for z in stats[1:]))
            numeric["intercept"]+=2
            with self.assertRaisesRegex(ValueError,"disagree"):
                f.predict(r,model,numeric)
