import unittest
from types import SimpleNamespace

import numpy as np

import structure_audit as audit
from structure_audit import test as t
from test_scope_examples import miniature,project


class Stability(unittest.TestCase):
    def test_structure(self):
        self.assertIn("structure_audit.py",audit.driver())
        sp = np.array([0,0,1,1])
        together = np.array([0]*4)
        clades = np.array([0,1,0,1])
        pair = np.array([0,0,1,1])
        self.assertEqual(t.structure(sp,clades,together),("join","multiple"))
        self.assertEqual(t.structure(sp,pair,together),("join","separate"))
        self.assertEqual(t.structure(sp,clades,pair),("rearrangement","mixed"))
        self.assertEqual(t.structure(sp,pair,pair),("pairs","unaltered"))
        self.assertEqual(t.structure(sp,together,np.array([1,0,0,0])),("split","one"))

    def test_reduced_scores(self):
        for mode in ("seq","phy"):
            d,b,alt,p = miniature()
            d.mode = mode
            if mode=="phy":
                d.guide = np.array([0,3],np.int32),np.array([1,2],np.int32)
                alt.events[1] = 4
            w = t.opt.affinity(p,d.called,.5,0.)
            data = t.evaluate(d,b[0],alt,dict(proposal=w,profile=w,second=-w))
            self.assertEqual(data["concur"],"profile")
            self.assertEqual(data["structure"],"rearrangement")
            self.assertEqual(data["omit"],"stable")
            self.assertEqual(data["exposed"],2)
            self.assertEqual(data["exact"],2)
            self.assertEqual(data["least_agreement"],1.)
            self.assertEqual(data["second_preserved"],0)
            with self.assertRaises(ValueError):
                t.evaluate(d,b[0],alt,dict(proposal=-w))

    def test_no_taxon_to_expose(self):
        d = SimpleNamespace(sp=np.array([0,1]),mode="seq",guide=(),group=np.arange(2),called=np.zeros(1,bool))
        a = project.assignment.Proposal(np.array([2,2]),np.array([0]),1,0,0,.4)
        block = project.assignment.Block(np.arange(2),np.array([0]),np.array([0]),np.array([1]))
        z = t.evaluate(d,block,a,dict.fromkeys(("proposal","profile","second"),np.array([4])))
        self.assertEqual(z["exposed"],0)
        self.assertIsNone(z["least_agreement"])
        self.assertEqual(z["omit"],"none")

    def test_instability(self):
        d,blocks,alt,p = miniature()
        d.group[:] = np.arange(3)
        d.called[:] = False
        alt.group[:] = 3
        alt.events[:] = 0
        vectors = dict.fromkeys(("proposal","profile","second"),np.array([10,9,-1]))
        actual = t.evaluate(d,blocks[0],alt,vectors)
        self.assertEqual((actual["full"],actual["exposed"],actual["matched"]),(2,3,2))
        self.assertEqual(actual["omit"],"variable")
        self.assertEqual(actual["least_agreement"],0.)
        movements = dict(added_tp=1,added_fp=2,removed_fp=0,lost_tp=0)
        audit.verify_counts([movements],movements,"all")
        with self.assertRaises(ValueError):
            audit.verify_counts([movements],dict(movements,added_tp=2),"all")
