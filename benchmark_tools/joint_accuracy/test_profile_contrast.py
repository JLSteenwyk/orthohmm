import unittest
import numpy as np

import profile_contrast as contrast


def example(sp,values,i=0,j=1):
    sp = np.array(sp)
    x,y = np.nonzero(np.triu(sp[:,None]!=sp[None,:],k=1))
    scores = np.array(values,dtype=float)
    m = contrast.block(sp,x,y,scores)
    np.testing.assert_array_equal(m,contrast.block(sp,y,x,scores))
    idx, = np.flatnonzero((x==i)&(y==j))
    return dict(zip(contrast.PROFILE,m[idx]))


class Contrasts(unittest.TestCase):
    def test_two(self):
        d = example([2,4],[-1])
        self.assertEqual(d["copy_min"],1)
        self.assertEqual(d["copy_fraction"],0)
        self.assertEqual(d["context_offset"],-1)
        self.assertEqual(d["winner_gap_low"],-1)
        self.assertEqual(d["variation_average"],-1)

    def test_same_pattern(self):
        a = example([0,1,2,2],[.3,.8,.2,.4,.1])
        self.assertAlmostEqual(a["spread_average"],0.,places=6)
        self.assertAlmostEqual(a["variation_average"],0.,places=6)
        self.assertAlmostEqual(a["context_offset"],np.log(2.))
        self.assertEqual(a["best_gap_average"],0.)
        self.assertEqual(a["paired_evidence"],1.)

    def test_different_pattern(self):
        a = example([0,1,2,2],[.3,.8,.2,.1,.4])
        self.assertAlmostEqual(a["spread_average"],np.log(16),places=6)
        self.assertAlmostEqual(a["variation_average"],.6)
        self.assertAlmostEqual(a["best_gap_average"],.75)
        self.assertAlmostEqual(a["opposite_peak"],np.log(2),places=6)
        b = example([0,1,2,2],[.3,.4,.1,.1,.4])
        for k in ("spread_average","variation_average","best_gap_average"):
            self.assertEqual(a[k],b[k])

    def test_quartet(self):
        # Pairs x:y, x:v, y:u, u:v. Multiplicative effects cancel.
        a = example([0,1,0,1],[.8,.2,.2,.8])
        b = example([0,1,0,1],[.4,.1,.2,.8])
        self.assertAlmostEqual(a["alignment_margin"],np.log(16),places=6)
        self.assertEqual(a["alignment_margin"],b["alignment_margin"])
        self.assertEqual(a["swap_margin"],0)
        c = example([0,1,0,1],[.2,.8,.8,.2])
        self.assertEqual(a["alignment_margin"],c["swap_margin"])
        self.assertAlmostEqual(c["swap_strength"],.6)

    def test_random_asymmetry(self):
        rng = np.random.default_rng(11)
        sp = rng.integers(0,17,size=72)
        x,y = np.nonzero(np.triu(sp[:,None]!=sp[None,:],1))
        v = rng.random(len(x),np.float32)
        v[::7] = -1.
        f = contrast.block(sp,x,y,v)
        np.testing.assert_array_equal(f,contrast.block(sp,y,x,v))
        order = rng.permutation(len(v))
        np.testing.assert_array_equal(f[order],contrast.block(sp,x[order],y[order],v[order]))
        self.assertTrue(np.isfinite(f).all())
        for bad in (v[:-1],v*np.nan,v+2):
            with self.assertRaises(ValueError):
                contrast.block(sp,x,y,bad)
