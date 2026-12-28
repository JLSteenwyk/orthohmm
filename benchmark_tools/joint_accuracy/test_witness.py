"""Constructed signal, exclusion, ambiguity and symmetry tests."""
import math
import unittest
from itertools import combinations

import numpy as np

from joint_occupancy import occupancy, propensity
from witness_graph import Observed, atoms, blocks, boundaries, graph, score
from witness_features import FIELDS, anchors, distance, features, presence


def example(reverse=False, tied=False):
    # Genes 0,1 in A, 2,3 in B, 4,5 in C; 6 in D and 7 in E.
    sp = np.array([0,0,1,1,2,2,3,4]+list(range(5))*8,np.int32)
    hits = [(i,i,5.) for i in range(len(sp))]
    for a,b,v in [(0,2,4.),(1,3,3.),(0,4,4.),(2,4,4.),
                  (3,5,4.),(1,5,3.),(6,7,3.5),(0,3,1.),(4,5,1.)]:
        hits.extend([(a,b,v),(b,a,v)])
    if tied:
        hits.extend([(0,5,4.),(5,0,4.),(6,4,3.5),(4,6,3.5)])
    for i in range(8):
        for a,b in combinations(range(8+i*5,13+i*5),2):
            hits.extend([(a,b,4.-i*.1),(b,a,4.-i*.1)])
    hits.append((0,2,4.))
    q,t,s = map(np.array,zip(*(hits[::-1] if reverse else hits)))
    groups = np.array([0]*6+[1,2]+[v for v in range(3,11) for _ in range(5)],np.int32)
    obs = Observed(list(map(str,range(len(sp)))),graph(sp,q,t,s),np.full(len(sp),160,np.int32),
                   groups,np.arange(len(sp)),np.arange(len(sp)))
    return obs


class Witness(unittest.TestCase):
    def test_graph(self):
        h = example().graph
        self.assertEqual(score(h,0,2),4.)
        self.assertEqual(score(h,0,3),1.)
        self.assertEqual(score(h,0,1),0.)
        self.assertEqual(h.best[0,1],2)
        self.assertEqual(h.runner[0,1],1.)
        self.assertEqual(h.best[0,0],-1)
        self.assertEqual(h.diag[0],5.)
        self.assertEqual(example(tied=True).graph.best[0,2],-1)
        with self.assertRaisesRegex(ValueError,"Conflicting"):
            graph([0,1,2,3],[0,0],[2,2],[4,5])
        with self.assertRaises(ValueError):
            graph([0,1,2,3],[1,2],[-1,0],[4,5])

    def test_nominations(self):
        obs = example()
        sets,p = boundaries(obs)
        self.assertIn((1,2),p)
        self.assertIn((0,0),p)
        tasks = blocks(sets,p,obs.graph.species)
        self.assertEqual(len(tasks.x),12+80+1)
        self.assertEqual(len(set(zip(tasks.x,tasks.y))),len(tasks.x))
        self.assertTrue((tasks.x<tasks.y).all())
        obs.lengths[6] = 100
        self.assertNotIn((1,2),boundaries(obs)[1])
        obs.lengths[6] = 160
        obs.source[7] = obs.source[6]
        self.assertNotIn((1,2),boundaries(obs)[1])
        obs.atom[:6] = 0
        self.assertNotIn((0,0),boundaries(obs)[1])
        empty = blocks([],[],np.zeros(0))
        self.assertEqual(len(empty.x),0)

    def test_protection(self):
        result = atoms(np.array([0,0,1,2,3,4]),np.array([0,0,0,0,1,1]),np.array([0,0,0,1,2,2]))
        self.assertEqual(len(set(result[:3])),1)
        self.assertEqual(len(set(result[2:])),4)

    def test_exclusion(self):
        obs = example()
        h,g = obs.graph,obs.group
        bg = anchors(h,g)
        v = np.arange(len(g))
        manual = occupancy(dict(zip(v,g)),dict(zip(v,h.species)))
        for a,b in [(0,1),(3,5),(4,4),(6,9)]:
            for s in range(5):
                self.assertAlmostEqual(presence(bg,s,a,b),propensity(manual[s],(a,b))[2])
        vals = [-math.log((4.-i*.1)/5.) for i in range(8)]
        self.assertAlmostEqual(distance(h,bg,0,1,0,1),sum(vals)/8)
        self.assertAlmostEqual(distance(h,bg,0,1,3,4),sum(vals[2:])/6)
        self.assertAlmostEqual(distance(h,bg,1,0,3,3),sum(vals[1:])/7)

    def test_signal(self):
        for ties in [False,True]:
            obs = example(False,ties)
            h,g = obs.graph,obs.group
            bg = anchors(h,g)
            x,y = np.array([0,0,6,8,10,1]),np.array([2,3,7,9,17,2])
            z = features(h,bg,g,x,y)
            self.assertEqual(z.shape,(6,len(FIELDS)))
            self.assertTrue(np.isfinite(z).all())
            np.testing.assert_array_equal(z,features(h,bg,g,y,x))
            rev = example(True,ties)
            np.testing.assert_array_equal(z,features(rev.graph,anchors(rev.graph,g),g,x,y))
            self.assertEqual(z[0,FIELDS.index("same")],int(not ties))
            self.assertEqual(z[1,FIELDS.index("two_copies")],int(not ties))
            self.assertAlmostEqual(z[0,FIELDS.index("self_fraction")],.8)


if __name__=="__main__":
    unittest.main()
