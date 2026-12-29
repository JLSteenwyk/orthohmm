import unittest
from itertools import product

import numpy as np

import lineage_review as review
import lineage_choice as choice
from lineage_review import rules, reader


class DirectionalChecks(unittest.TestCase):
    def test_selections(self):
        self.assertIn("lineage_readback.py", review.driver())
        levels = np.array([(a,b,c) for a,b,c in product(range(4),range(5),range(2))
                           if not (a and b)], dtype=np.int8)
        for m in ("seq","phy"):
            for plan in rules.policies(m).values():
                self.assertEqual(rules.select(levels,plan).tolist(),
                                 [reader.allowed(t,plan) for t in levels])

    def test_witness_dictionary(self):
        rng = np.random.default_rng(87925)
        for n in range(4,24):
            for trial in range(6):
                species = rng.integers(0,5,n)
                roots = rng.integers(0,2+trial%2,n)
                if len(set(roots)) < 2:
                    continue
                pairs = [(i,j) for i,j in zip(*np.triu_indices(n,1)) if species[i]!=species[j]]
                similarity = np.zeros((n,n))
                bg = np.zeros_like(similarity)
                rates = rng.choice([-.1,.2,.4,.8],(5,5))
                for i,j in pairs:
                    similarity[i,j] = similarity[j,i] = rng.choice([-1.,.3,.4,.5])
                    bg[i,j] = bg[j,i] = rates[tuple(sorted([species[i],species[j]]))]
                a = rules.parent_support(species,roots,similarity,bg)
                b = reader.split_support(species,[0]*n,roots,{k:similarity[k] for k in pairs},
                                         {k:bg[k] for k in pairs})
                self.assertEqual(a,b)

    def test_thresholds(self):
        counts = [dict(key=k+"1",joins="1",splits="2") for k in "DU"]
        good = dict(eligible=True,d_precision=.02,d_recall=.005,d_f1=.013)
        ref = dict(d_precision=.001,d_recall=-.005,d_f1=.002)
        grid = rules.policies("phy")
        def vote(name="C_R", interval=0., changes=None):
            return review.score("phy", grid[name], {k:(good,dict(d_precision=interval,d_recall=0.)) for k in "DU"},
                           {k:(changes or ref,{}) for k in "DU"}, counts)
        self.assertTrue(vote()["eligible"])
        self.assertEqual(vote("SA_QA")["cost"],6)
        self.assertFalse(vote("none_H")["eligible"])
        self.assertFalse(vote("P_none")["eligible"])
        self.assertFalse(vote(interval=-1e-10)["eligible"])
        for key,value in (("d_recall",-.005001),("d_f1",.0019999)):
            self.assertFalse(vote(changes=dict(ref, **{key:value}))["eligible"])
        self.assertTrue(vote(changes=dict(ref,d_recall=.001,d_f1=.0015))["eligible"])
        counts[0]["splits"] = "0"
        self.assertFalse(vote()["eligible"])

    def test_independent_rank(self):
        self.assertIn("lineage_choice.py", choice.driver())
        rng = np.random.default_rng(982)
        for mode in ("seq","phy"):
            for spec in rules.policies(mode).values():
                counts, row, direct, paired = [], {}, {}, {}
                for k in "DU":
                    first = dict(eligible=True, d_precision=.01, d_recall=.01, d_f1=.01)
                    second = dict(d_precision=rng.choice([-.005001,-.005,.0001]), d_recall=.0002,
                                  d_f1=rng.choice([.00015,.002,.0021]))
                    lower = dict(d_precision=rng.choice([0.,.01,-1e-8]), d_recall=.002)
                    if k=="D" and rng.random() < .15:
                        first.update(eligible=False, exclusions="mock")
                    direct[k], paired[k] = (first,lower), (second,{})
                    row[k+"_baseline_pass"] = first["eligible"]
                    counts.append(dict(key=k+"1", joins=2, splits=3))
                    row[k+"_joins"], row[k+"_splits"] = 2,3
                    for z,metric in zip("prf", choice.gates.RATIOS):
                        row[k+"_vs_R138_"+z] = first["d_"+metric]
                        row[k+"_vs_J047_"+z] = second["d_"+metric]
                        if z!="f":
                            row[k+"_lower_"+z] = lower["d_"+metric]
                verified = choice.eligibility(spec,row)
                original = review.score(mode,spec,direct,paired,counts)
                self.assertEqual(verified, {k:original[k] for k in verified})
