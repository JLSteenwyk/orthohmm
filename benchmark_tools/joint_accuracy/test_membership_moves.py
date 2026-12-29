import unittest
from types import SimpleNamespace

import numpy as np

import ancestry_check
import membership_moves as m


def canon(g):
    return tuple(next(j for j,b in enumerate(g) if a==b) for a in g)


def compare(w,g):
    return sum(int(w[i,j]) for i in range(len(g)) for j in range(i) if g[i]==g[j])


def exact_step(w,g):
    initial = g = canon(g)
    n = len(g)
    steps = 0
    while True:
        gain = compare(w,g)
        better = set()
        for i in range(n):
            for h in (*set(g),n):
                alt = canon(g[:i]+(h,)+g[i+1:])
                s = compare(w,alt)
                if s>gain:
                    gain,better = s,{alt}
                elif s==gain:
                    better.add(alt)
        if gain==compare(w,g):
            return g,gain,True,steps
        if len(better)!=1:
            return initial,compare(w,initial),False,steps
        g, = better
        steps+=1


class LocalAssignment(unittest.TestCase):
    def test_all_moves(self):
        rng = np.random.default_rng(91662)
        for n in range(2,10):
            for _ in range(12):
                w = np.triu(rng.integers(-4,5,(n,n)),1)
                w = w+w.T
                g = rng.integers(0,n,size=n,dtype=np.int32)
                first = m.climb(w,g)
                self.assertEqual((tuple(first[0]),*first[1:]),exact_step(w,g))

    def test_duplicate_partition_and_conflicting_tie(self):
        w = np.array([[0,2],[2,0]],np.int64)
        for sign,g in ((1,[0,1]),(-1,[0,0])):
            a,s,ok,k = m.climb(sign*w,np.array(g,np.int32))
            self.assertTrue(ok)
            self.assertEqual(k,1)
            self.assertEqual(len(set(a)),1 if sign==1 else 2)
        w = np.array([[0,1,1],[1,0,-3],[1,-3,0]],np.int64)
        x = np.arange(3,dtype=np.int32)
        self.assertFalse(m.climb(w,x)[2])
        result,ok,gain,s,k = m.solution(w,x,x)
        self.assertFalse(ok)
        np.testing.assert_array_equal(result,x)
        self.assertEqual(gain,0)

    def test_permutations(self):
        rng = np.random.default_rng(531)
        for _ in range(24):
            n = 13
            sp = rng.integers(0,4,n)
            w = np.triu(rng.integers(-18,25,(n,n)),1)
            w = (w+w.T)*(sp[:,None]!=sp[None,:])
            a = rng.integers(0,4,n,dtype=np.int32)
            g,ok,delta,s,k = m.solution(w,sp,a)
            self.assertEqual(compare(w,g)-compare(w,a),delta)
            for i in range(4):
                p = rng.permutation(n)
                alt,t,d,_,_ = m.solution(w[np.ix_(p,p)],sp[p],a[p])
                self.assertEqual((t,d),(ok,delta))
                self.assertEqual(canon(alt),canon(g[p]))

    def test_whole_partition(self):
        sp = np.arange(3)
        x,y = np.triu_indices(3,1)
        d = SimpleNamespace(group=np.array([0,0,0]),sp=sp,called=np.ones(3,bool),
              mode="seq",tasks=SimpleNamespace(x=x,y=y))
        blocks = [m.assignment.Block(sp,np.arange(3),x,y)]
        result,a,b = m.propose(d,blocks,np.array([.91,.1,.03]),.5,0.)
        self.assertEqual(ancestry_check.verify(d,blocks,result.group,result.events),1)
        self.assertEqual(result.replacements,1)
        self.assertEqual(tuple(result.events),(0,-1,-1))
        self.assertAlmostEqual(result.gain,.87)
        self.assertEqual((a,b),(1,0))
        d.mode = "phy"
        with self.assertRaises(ValueError):
            m.propose(d,blocks,np.array([.91,.1,.03]),.5,0.)
