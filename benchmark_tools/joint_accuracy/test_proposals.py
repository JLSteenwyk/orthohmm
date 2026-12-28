import unittest
import numpy as np

from ancestry_cases import Observed,Interactions
from ancestry_check import verify,witness
from ancestry_features import FIELDS
from ancestry_propose import prepare,propose,generate
from ancestry_scopes import Scopes


def design(sp,group,left=(),right=()):
    sp = np.asarray(sp,np.int32)
    g = np.asarray(group,np.int32)
    n = len(g)
    x,y = np.triu_indices(n,1)
    keep = sp[x]!=sp[y]
    x,y = x[keep].astype(np.int32),y[keep].astype(np.int32)
    counts = np.bincount(g)
    ok = np.array([len(set(sp[g==i]))>1 for i in range(len(counts))])
    scope = Scopes(g,np.zeros(n,np.int32),ok,np.array([True]),1,0)
    mode = "phy" if len(left) else "seq"
    guide = (np.array(left,np.int32),np.array(right,np.int32)) if mode=="phy" else ()
    called = g[x]==g[y]
    z = np.zeros((len(x),len(FIELDS[mode])))
    if mode=="phy":
        z[:,FIELDS["phy"].index("original_pair")]=called
    d = Observed("test","artificial",mode,sp,g,g,scope,Interactions(x,y),called,z,guide)
    d.validate()
    return d


class Proposals(unittest.TestCase):
    def test_gains(self):
        for guide in [(),([0,2,4],[1,3,5])]:
            d = design([0,1,2,3],[0,0,1,1],*guide)
            q = np.array([.05,.95,.06,.1,.94,.07])
            blocks = prepare(d,"linked")
            h = propose(d,blocks,q,.5,0)
            self.assertEqual(h.replacements,1)
            self.assertEqual(verify(d,blocks,h.group,h.events),1)
            np.testing.assert_array_equal(h.called(d.called),[0,1,0,0,1,0])
            self.assertAlmostEqual(h.gain,1.77)
            bad = h.group.copy()
            bad[0]=1
            with self.assertRaises(ValueError):
                verify(d,blocks,bad,h.events)
            e = h.events.copy()
            e[1]=-2
            with self.assertRaises(ValueError):
                verify(d,blocks,h.group,e)
            h = propose(d,blocks,d.called.astype(float),.5,0)
            self.assertEqual(h.gain,0)
            self.assertEqual(verify(d,blocks,h.group,h.events),0)

    def test_orphan(self):
        d = design([0,1,1,2],[0,0,1,2])
        p = np.full(len(d.called),.99)
        opts = list(generate(d,{"test":p}))
        self.assertEqual(len(opts),20)
        for tag,h in opts:
            self.assertEqual(verify(d,prepare(d,tag["scope"]),h.group,h.events),h.replacements)
            joins = tag["scope"]=="linked" and .99>tag["t"]+tag["b"]
            self.assertEqual(len(set(h.group)),1 if joins else 3)
        tied = propose(d,prepare(d,"linked"),np.full(len(d.called),.65),.5,.15)
        self.assertEqual(tied.replacements,0)

    def test_invalid_history(self):
        guide = (np.array([0,3]),np.array([1,2]))
        sp = np.array([0,1,2])
        x,y = np.triu_indices(3,1)
        g = np.zeros(3)
        self.assertIsNone(witness(sp,guide,x,y,[3,4,4],g))
        self.assertIsNone(witness(sp,guide,x,y,[-1,4,4],g))
        for event in ([3,4,-1],[3,3,4],[3,-1,-1],[-1,-1,-1]):
            with self.assertRaises(ValueError):
                witness(sp,guide,x,y,event,g)

    def test_random(self):
        rng = np.random.default_rng(572)
        for n in [8,16,25]:
            for _ in range(4):
                sp = np.arange(n)%4
                rng.shuffle(sp)
                g = np.arange(n)//4
                for guide in [(),([0,2,4],[1,3,5])]:
                    d = design(sp,g,*guide)
                    p = rng.random(len(d.called))
                    b = prepare(d,"linked")
                    h = propose(d,b,p,.5,.15)
                    self.assertEqual(verify(d,b,h.group,h.events),h.replacements)
                    prior = d.called.astype(float)
                    value = p-.5+.15*(2*prior-1.)
                    self.assertAlmostEqual(h.gain,float(value@(h.called(d.called)-prior)),places=7)
                    if not h.replacements:
                        np.testing.assert_array_equal(h.group,g)


if __name__=="__main__":
    unittest.main()
