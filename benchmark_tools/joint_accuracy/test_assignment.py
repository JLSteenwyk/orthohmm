"""Independent brute force, tie and order controls for J009."""
from itertools import combinations
import unittest

import numpy as np

from ancestry_opt import SCALE,_exact,_greedy,affinity,phylogeny,sequence


def partitions(n):
    if n==0:
        yield []
        return
    for p in partitions(n-1):
        for i in range(len(p)):
            yield p[:i]+[p[i]+[n-1]]+p[i+1:]
        yield p+[[n-1]]


def brute(w,k):
    best = -1
    choices = []
    for blocks in partitions(len(w)):
        score = 0
        ok = True
        for block in blocks:
            if len(block)<2:
                continue
            s = sum(w[a,b] for a,b in combinations(block,2) if a<k<=b)
            if s<=0:
                ok = False
                break
            score+=s
        if ok and score>=best:
            if score>best:
                choices = []
                best = score
            choices.append({(a,b) for block in blocks for a,b in combinations(block,2)})
    return choices


def simple(w,c,average):
    # Naive recomputation for tie-free scores.
    groups = [[g] for g in range(len(w))]
    while len(groups)>1:
        ranked = []
        for i,j in combinations(range(len(groups)),2):
            d = np.ix_(groups[i],groups[j])
            v = w[d].sum()
            n = c[d].sum() if average else 1
            if v>0:
                ranked.append((v/n,i,j))
        if not ranked:
            break
        _,i,j = max(ranked)
        groups[i]+=groups[j]
        del groups[j]
    return {frozenset(s) for s in groups}


def parts(y):
    return {frozenset(np.flatnonzero(y==i)) for i in set(y)}


def undirected(size,rng):
    r = rng.integers(-10**9,10**9,(size,size))
    return np.tril(r,-1)+np.tril(r,-1).T


class Assign(unittest.TestCase):
    def test_affinity(self):
        p = np.array([.5,.5])
        np.testing.assert_array_equal(affinity(p,np.array([True,False]),.5,.15),
                                      [int(.15*SCALE),-int(.15*SCALE)])
        with self.assertRaises(ValueError):
            affinity(p,np.array([1,0]),.5,.15)

    def test_exhaustive(self):
        rng = np.random.default_rng(64)
        for n in range(2,8):
            for k in range(1,n):
                for _ in range(7):
                    w = rng.integers(-3,4,size=(n,n))
                    w = np.triu(w,1)
                    w = w+w.T
                    w[:k,:k],w[k:,k:] = 0,0
                    expected = brute(w,k)
                    result,ok = _exact(w,k)
                    self.assertEqual(ok,len(expected)==1)
                    if ok:
                        found = {(a,b) for a,b in combinations(range(n),2) if result[a]==result[b]}
                        self.assertEqual(expected[0],found)

    def test_greedy(self):
        rng = np.random.default_rng(77)
        for size in (5,8,17):
            for average in (True,False):
                for _ in range(12):
                    w = undirected(size,rng)
                    sp = rng.integers(0,4,size)
                    counts = (sp[:,None]!=sp).astype(np.int64)
                    w *= counts
                    labels,ok = _greedy(w,counts,average)
                    self.assertTrue(ok)
                    self.assertEqual(parts(labels),simple(w,counts,average))

    def test_ambiguous(self):
        w = np.array([[0,2,-3],[2,0,2],[-3,2,0]])
        sp = np.arange(3,dtype=np.int32)
        self.assertFalse(sequence(w,sp)[1])
        w[2,0],w[0,2] = 0,0
        self.assertEqual(parts(sequence(w,sp)[0]),{frozenset(range(3))})
        # Equal maxima in disjoint components are simultaneously valid.
        w = np.array([[0,3,1,-1],[3,0,0,2],[1,0,0,3],[-1,2,3,0]])
        y,ok = sequence(w,np.arange(4))
        self.assertTrue(ok)
        self.assertEqual(len(set(y)),1)

    def test_phy(self):
        # A and B share two sister copies. Both are co-orthologs of C.
        sp = np.array([0,1,0,1,2],np.int32)
        left,right = np.array([0,3],np.int32),np.array([1,2],np.int32)
        w = np.array([[0,9,0,-20,3],[9,0,-20,0,4],[0,-20,0,9,3],
                      [-20,0,9,0,4],[3,4,3,4,0]],np.int64)
        label,events,unique,large = phylogeny(w,sp,left,right)
        self.assertTrue(unique)
        self.assertEqual(large,0)
        self.assertEqual(len(set(label)),1)
        self.assertEqual(int(sum((events>0).ravel())),12)
        self.assertEqual(events[0,1],3)
        self.assertEqual(events[0,4],4)
        self.assertEqual(events[0,3],-1)
        self.assertEqual(events[1,3],-1)
        w[4,:],w[:,4] = -5,-5
        y,ev,ok,_ = phylogeny(w,sp,left,right)
        self.assertTrue(ok)
        self.assertEqual(len(set(y)),3)
        self.assertTrue((ev[4,:]==-1).all())
        with self.assertRaises(ValueError):
            phylogeny(w,sp,left[:1],right[:1])
        for broken in ([1,1],[1,4],[0,2],[1,-1]):
            with self.assertRaises(ValueError):
                phylogeny(w,sp,left,np.array(broken,np.int32))

    def test_reverse(self):
        rng = np.random.default_rng(531)
        left,right = np.array([0,2,4],np.int32),np.array([1,3,5],np.int32)
        fallback = False
        for n in (6,8,22):
            sp = np.arange(n,dtype=np.int32)%4
            for _ in range(9):
                w = undirected(n,rng)*(sp[:,None]!=sp)
                perm = rng.permutation(n)
                reverse = np.argsort(perm)
                v = w[np.ix_(perm,perm)]
                h,ev,unique,large = phylogeny(w,sp,left,right)
                hh,ee,same,_ = phylogeny(v,sp[perm],right,left)
                self.assertTrue(unique and same)
                fallback |= large>0
                self.assertEqual(parts(h),parts(hh[reverse]))
                np.testing.assert_array_equal(ev,ee[np.ix_(reverse,reverse)])
                self.assertEqual(parts(sequence(w,sp)[0]),parts(sequence(v,sp[perm])[0][reverse]))
        self.assertTrue(fallback)


if __name__=="__main__":
    unittest.main()
