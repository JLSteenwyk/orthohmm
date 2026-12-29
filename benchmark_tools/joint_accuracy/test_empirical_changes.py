from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest.mock import Mock

import numpy as np
import unittest

import empirical_changes as m
from common import write


class ScopeChanges(unittest.TestCase):
    def test_masks(self):
        a = np.array([1,1,0,0,1,0],bool)
        b = np.array([1,0,1,0,0,1],bool)
        ref = SimpleNamespace(x=np.array([0,2,0,1,-1,2]),y=np.array([1,3,1,3,0,0]),
                       eligible=np.array([1,1,1,1,0,1],bool),macro=True,positive=a)
        before = SimpleNamespace(ref=ref,tp=a&b,pred=b)
        scope,ok = np.array([0,0,1,1]),np.array([True,False])
        self.assertEqual(m.potential(before,scope,ok),dict(tp=1,fp=1,fn=0))
        ref.macro = False
        before.fp = {(14,0,1),(0,2,3),(14,1,3)}
        self.assertEqual(m.potential(before,scope,ok),dict(tp=1,fp=1,fn=0))
        before.fp = {(2,3),(1,2)}
        self.assertEqual(m.potential(before,scope,ok)["fp"],0)
        ok[1] = True
        self.assertEqual(m.potential(before,scope,ok),dict(tp=1,fp=1,fn=1))

    def test_pillars(self):
        names = list("abcdef")
        old,new = np.array([1,1,1,2,3,4]),np.array([1,2,2,2,3,4])
        def total(obj):
            return {**obj["counts"],**obj["metrics"]}
        with TemporaryDirectory() as t:
            f = Path(t)
            write(f/"reference_groups.json",{"A":["a","b"],"B":["c","d"],"C":["e","f"]})
            prev = m.metrics.pillar_score(f,names,old)[0]
            now = m.metrics.pillar_score(f,names,new)[0]
            change = m.pillar_changes(prev,now,f,names,old,new)
            self.assertEqual([change[k] for k in ("retained_tp","retained_fp","lost_tp",
                              "removed_fp","added_tp","added_fp")],[0,1,1,1,1,1])
            possible = m.pillar_potential(f,names,old,np.array([0,0,0,0,1,1]),np.array([True,False]))
            self.assertEqual(possible,dict(tp=1,fp=2,fn=1))
            m.reach(total(prev),possible,change)
            with self.assertRaises(ValueError):
                m.reach(total(prev),dict(possible,fn=0),change)
            row = m.report("YGOB",total(prev),total(now),prev,now,change,300)
            self.assertEqual(row["delta_recall"],0.)
            self.assertGreater(row["recall_upper"],0.)
            with self.assertRaises(ValueError):
                m.check(total(prev),total(now),dict(change,added_tp=2))

    def test_pooled_and_direct(self):
        for key in ("TreeFam-A","VGNC"):
            fake = SimpleNamespace(ref=SimpleNamespace(name=key))
            self.assertEqual(m.interval(key,fake,fake),{})
        d = Mock()
        d.qfo.score.return_value = ({"VGNC":[(3.,2.,5.,1.)]},None)
        for mode,file,kind in (("phy","pairs.tsv","native"),("seq","groups.txt","named")):
            x = m.direct(d,mode,Path("test"))
            d.qfo.score.assert_called_with(Path("test")/file,kind)
            self.assertEqual(x["VGNC"]["recall"],.375)
        with self.assertRaises(ValueError):
            m.direct(d,"bad",Path("test"))

    def test_intersection(self):
        g = np.array([0,0,0,1,1,1])
        h = np.array([2,1,2,1,1,3])
        t = m.cross(g,h)
        np.testing.assert_array_equal(t[:,None]==t,(g[:,None]==g)&(h[:,None]==h))
        with self.assertRaises(ValueError):
            m.cross(g,h[:-1])
        with self.assertRaises(ValueError):
            m.cross(g,h+6)
