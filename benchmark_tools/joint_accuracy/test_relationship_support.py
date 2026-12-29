import unittest
import numpy as np

import relationship_support as r


def item(sp,values,tree=None,n=None):
    sp = np.asarray(sp)
    taxa = n or (len(tree[0])+1 if tree else max(sp)+1)
    levels = r.logic.split_levels(*tree) if tree else np.empty((0,0),np.int32)
    x,y = np.nonzero(np.triu(sp[:,None]!=sp[None,:],1))
    p = np.array(values,float)
    u = r.block(sp,x,y,p,levels,taxa)
    v = r.block(sp,y,x,p,levels,taxa)
    np.testing.assert_array_equal(u,v)
    cols = r.RELATIONS["phy" if tree else "seq"]
    return dict(zip(cols[-u.shape[1]:],u[0]))


class Relationships(unittest.TestCase):
    def test_three_species(self):
        # ((0,2),1). Only the nearer pair 0,2 anchors the implication.
        tree = ([0,3],[2,1])
        a = item([0,1,2],[.4,1.,0.],tree)
        b = item([0,1,2],[.4,0.,1.],tree)
        c = item([0,1,2],[.4,.9,.75],tree)
        self.assertEqual(a["inner_conflict_mean"],1.)
        self.assertEqual(b["inner_conflict_mean"],0.)
        self.assertEqual(a["inner_support_max"],0.)
        self.assertAlmostEqual(c["inner_support_mean"],.4)
        self.assertEqual(a["outer_coverage"],-1.)
        for v in ([1.,0.],[0.,1.]):
            group = item([0,1,2],[.4,*v])
            self.assertEqual(group["all_conflict_mean"],1.)

    def test_outgroup_cannot_prove_orthology(self):
        tree = ([0,3],[1,2])
        a = item([0,1,2],[.5,1.,1.],tree)
        b = item([0,1,2],[.5,1.,0.],tree)
        self.assertEqual(a["outer_support_max"],0.)
        self.assertEqual(a["outer_conflict_max"],0.)
        self.assertEqual(b["outer_conflict_max"],1.)
        self.assertEqual(a["inner_coverage"],-1.)
        self.assertEqual(item([0,1,2],[.5,1.,1.])["all_support_max"],1.)

    def test_missing_is_not_negative(self):
        for n in (2,7):
            q = item([0,1],[.5],n=n)
            self.assertEqual(q["all_coverage"],-1. if n==2 else 0.)
            self.assertEqual(q["all_conflict_max"],-1.)
            self.assertEqual(q["rival_high"],-1.)
        a = item([0,1,2,2],[.5,1.,0.,0.,1.])
        self.assertEqual(a["all_separate_max"],1.)
        self.assertEqual(a["all_conflict_mean"],1.)
        b = item([0,1,2,2,3],[.5,1.,0.,1.,0.,1.,1.,.5,.4])
        self.assertEqual(b["all_multi_fraction"],.5)
        self.assertEqual(b["all_conflict_mean"],.5)
        self.assertEqual(b["all_support_mean"],.5)

    def test_rival_and_invalid_scope(self):
        q = item([0,1,1,0],[.6,.2,.95,.1])
        self.assertAlmostEqual(q["gap_low"],-.35)
        self.assertAlmostEqual(q["gap_high"],.4)
        for v in ([.3,.1,1.1],[0.,np.nan,0.],[.1,.2]):
            with self.assertRaises(ValueError):
                item([0,1,2],v)
        with self.assertRaisesRegex(ValueError,"duplicated"):
            r.block(np.arange(3),np.array([0,0,1]),np.array([1,1,2]),
                    np.array([.7,.8,.6]),np.zeros((0,0),int),3)

    def test_combined_order(self):
        rng = np.random.default_rng(391)
        sp = rng.integers(0,5,size=29)
        x,y = np.nonzero(np.triu(sp[:,None]!=sp[None,:],1))
        p,c = rng.random(len(x)),rng.random(len(x))>.3
        blocks = [r.profile.assignment.Block(np.arange(len(sp)),np.arange(len(p)),x,y)]
        for m,tree in (("seq",()),("phy",([0,1,5,7],[2,3,6,4]))):
            z = rng.random((len(x),len(r.profile.FIELDS[m])),np.float32)
            full = r.evidence(m,5,sp,blocks,c,tree,z,p,check=True)
            self.assertEqual(full.shape,(len(p),r.SETS[m]["combined"]))
            np.testing.assert_array_equal(full[:,r.SETS[m]["relational"]:],z)
            np.testing.assert_array_equal(full[:,0],p.astype(np.float32))
            np.testing.assert_array_equal(full[:,1],c)
            with self.assertRaises(ValueError):
                r.evidence(m,5,sp,[],c,tree,z,p)
