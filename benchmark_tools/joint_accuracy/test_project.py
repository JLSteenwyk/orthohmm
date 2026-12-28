import unittest
import numpy as np

from witness_cases import Design
from witness_graph import blocks
from witness_project import project,reciprocal,join_scores


def sample():
    # Group 0 (A,B,C), groups 1,2,3 (D,E,F). The first two genes
    # in 0 form a protected reconciled atom. Group 4 is not nominated.
    sp = np.arange(9)
    g = np.array([0,0,0,1,2,3,4,4,4],np.int32)
    a = np.array([0,0,1,2,3,4,5,6,7])
    sets = [np.flatnonzero(g==i) for i in range(5)]
    t = blocks(sets,[(0,0),(0,1),(1,2),(2,3)],sp)
    return Design("unit","none","phy",sp,g,a,t,None)


class Rules(unittest.TestCase):
    def test_split(self):
        d = sample()
        # A-B can never split. B-C alone at .50 keeps all connected.
        p = np.array([0.,.25,.5,.1,.1,.1,1.,1.])
        check = list(project(d,p))
        self.assertEqual(len(check),20)
        for h in check:
            same = h.groups[0]==h.groups[2]
            self.assertEqual(same,h.cut<=.5)
            self.assertEqual(h.groups[0],h.groups[1])
            self.assertEqual(len(set(h.groups[6:])),1)
            self.assertEqual(len(h.added),0)
        np.testing.assert_array_equal(check[0].groups,d.group)
        d.atom[1] = 8
        h = next(project(d,p,[(.2,0.)]))
        self.assertEqual(len(h.splits),0)

    def test_uncompared(self):
        d = sample()
        d.atom[1] = 8
        # Restrict observations: atom 8 has no evidence for or against.
        d.tasks.x[0],d.tasks.y[0] = 0,2
        d.tasks.x[2],d.tasks.y[2] = 0,2
        out = next(project(d,np.zeros(8),[(.2,0.)]))
        np.testing.assert_array_equal(out.groups,d.group)

    def test_conflicts(self):
        d = sample()
        p = np.array([1.,.4,.1,1.,.97,.97,.93,.98])
        h,k,l = list(project(d,p,[(.2,.98),(.8,.98),(0.,.995)]))
        np.testing.assert_array_equal(h.added,[3,4,5,7])
        np.testing.assert_array_equal(h.groups,[0,0,0,0,2,2,4,4,4])
        np.testing.assert_array_equal(k.edges,[3])
        self.assertNotEqual(k.groups[0],k.groups[3])
        self.assertEqual(len(l.added),0)
        with self.assertRaises(ValueError):
            next(project(d,p[:-1]))
        with self.assertRaises(ValueError):
            next(project(d,p*2))
        with self.assertRaises(ValueError):
            next(project(d,p,[(np.nan,0.)]))
        d.atom[3] = 0
        with self.assertRaises(ValueError):
            next(project(d,p,[(.2,0.)]))

    def test_tie(self):
        t = sample().tasks
        p = np.ones(8)
        s = join_scores(t,p)
        blocked = np.zeros(5,np.bool_)
        self.assertFalse(len(reciprocal(t,s,blocked,.98)))
        s[2]=.99
        self.assertEqual(list(reciprocal(t,s,blocked,.98)),[1,3])


if __name__=="__main__":
    unittest.main()
