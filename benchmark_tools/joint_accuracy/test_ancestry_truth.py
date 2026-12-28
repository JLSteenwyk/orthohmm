import unittest

import numpy as np
from threadpoolctl import threadpool_limits

from test_effects import example
from ancestry_audit import classify
from ancestry_cases import Observed,Interactions,strata,target
from ancestry_features import FIELDS
from ancestry_learn import diagnose,fit,sample
from ancestry_scopes import Scopes
from joint_effects import member
from witness_cases import pair_code
from witness_learn import predict


def constructed(mode):
    obs,_ = example(mode)
    d = obs.design
    # Two original blocks; extend to all nine to include every correct pair.
    x,y = np.triu_indices(9,1)
    calls = member(pair_code(x,y,9),obs.calls)
    local = np.array([0,0,0,0,0,0,1,1,1])
    scope = Scopes(local,np.zeros(9,int),np.ones(2,bool),np.ones(1,bool),1,0)
    z = np.zeros((len(x),len(FIELDS[mode])))
    if mode=="phy":
        z[:,FIELDS[mode].index("original_pair")] = calls
    guide = (np.arange(8),np.arange(1,9)) if mode=="phy" else ()
    source = d.group.copy()
    if mode=="phy":
        source[2] = source[3]
        z[0,FIELDS[mode].index("gene_tree")] = 1
        z[0,FIELDS[mode].index("uncertain")] = 1
    obs.design = Observed("D0","both",mode,d.sp,d.group,source,scope,Interactions(x,y),calls,z,guide)
    obs.founder = local[x]==local[y]
    return obs


class Tests(unittest.TestCase):
    def test_labels(self):
        for mode in ("seq","phy"):
            obs = constructed(mode)
            d = obs.design
            d.validate()
            size = int(target(obs).sum())
            self.assertEqual(size,18 if mode=="seq" else len(obs.truth))
            if mode=="phy":
                self.assertEqual(strata(d)[0],"uncertain")
                self.assertIn("recovery",strata(d))
            rows,caps = classify(obs)
            self.assertEqual(caps[1]["outside_fn"],0)
            self.assertEqual(caps[1]["ceiling_p"],1.)
            self.assertEqual(sum(r["fn"] for r in rows),obs.status["fn"])
            self.assertEqual(sum(r["fp"] for r in rows),obs.status["fp"])
            s = sample(obs)
            diagnosis = list(diagnose(s,s.label))
            self.assertEqual(sum(r["squared_error"] for r in diagnosis),0)
            self.assertEqual(sum(r["n"] for r in diagnosis),len(s.z))
            d.called[-3] = not d.called[-3]
            with self.assertRaises(ValueError):
                d.validate()

    def test_full(self):
        rng = np.random.default_rng(542)
        z = rng.normal(size=(601,61))
        y = z[:,-1]>0
        weight = np.ones(len(z))
        with threadpool_limits(limits=1):
            model = fit(z,y,weight,61)
            self.assertGreater(np.mean((predict(model,z)>.5)==y),.97)
            with self.assertRaises(ValueError):
                fit(z,y,weight,62)
            with self.assertRaises(ValueError):
                fit(z,y,-weight,61)


if __name__=="__main__":
    unittest.main()
