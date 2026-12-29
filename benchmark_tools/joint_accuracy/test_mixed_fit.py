import unittest
import numpy as np

import mixed_fit as m


def panel(keys):
    return [m.Example(k,v,np.zeros((n,3)),np.arange(n)%2==0,
                         np.full(n,"included"),np.arange(n)%2>0)
            for k in keys for n,v in enumerate(m.cases.views(k),start=3)]


class Calibration(unittest.TestCase):
    def test_partition(self):
        done = set()
        self.assertIn("mixed_fit.py",m.driver())
        for i in range(4):
            train,test = m.partition(i)
            self.assertFalse(set(train)&set(test))
            self.assertFalse(set(test)&done)
            done.update(test)
            self.assertEqual(sum(len(m.cases.views(k)) for k in train),30)
            self.assertEqual(sum(len(m.cases.views(k)) for k in test),10)
            self.assertEqual(len(set(k[0] for k in test)),2)
        self.assertEqual(done,set(m.cases.KEYS))
        with self.assertRaises(ValueError):
            m.partition(4)

    def test_equal_weight(self):
        train,test = m.partition(0)
        rows = panel(train)
        z,y,w = m.training(rows,train)
        self.assertAlmostEqual(w.mean(),1.)
        self.assertEqual(len(z),len(y))
        offset = 0
        for item in rows:
            n = len(item.y)
            block = w[offset:offset+n]
            offset+=n
            self.assertAlmostEqual(block.sum()*len(m.cases.views(item.key)),len(z)/12)
            self.assertEqual(block.min(),block.max())
        for invalid in (rows[:-1],rows[::-1],rows+[rows[0]],rows+panel(test)):
            with self.assertRaises(ValueError):
                m.training(invalid,train)

    def test_status(self):
        item = panel(("U0",))[0]
        p = np.array([.95,.2,.35])
        a,b = m.bins(item,p)
        self.assertEqual((a["count"],b["count"]),(2,1))
        self.assertAlmostEqual(a["brier"],(.05**2+.65**2)/2)
        self.assertAlmostEqual(b["brier"],.2**2)
