from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace
import unittest

import numpy as np

import scope_examples as ex
from scope_examples import evidence as ev,project


def miniature():
    d = SimpleNamespace(mode="seq",sp=np.arange(3),called=np.array([True,False,False]),
        tasks=ex.cases.ancestry.Interactions(*np.triu_indices(3,1)),guide=(),group=np.array([0,0,1]),
        z=np.zeros((3,len(ev.dense.FIELDS["seq"])),dtype=np.float32))
    blocks = [project.assignment.Block(d.sp,np.arange(3),*d.tasks)]
    answer = np.array([.05,.95,.3])
    alt = project.assignment.Proposal(np.array([3,4,3]),np.array([-1,0,-1]),1,0,0,1.)
    return d,blocks,alt,answer


class Evidence(unittest.TestCase):
    def test_split(self):
        self.assertIn("scope_examples.py",ex.driver())
        for mode in ev.FIELDS:
            labels = ev.FIELDS[mode]
            self.assertEqual(len(labels),len(set(labels)))
            self.assertLessEqual(set(ev.signals(mode)),set(ev.dense.FIELDS[mode]))
            for j in range(4):
                folders = ex.paths(Path("."),j,mode)
                self.assertEqual(len(folders),len(set(folders)))
                self.assertEqual(sum(p.name.startswith("J043-") for p in folders),3)

    def test_directions(self):
        for lo,hi,expected in ((.05,.95,[1,1,1]),(.2,.8,[1,1,0]),(.5,.5,[1,0,0]),(.51,.49,[0,0,0])):
            pair = np.array([lo,hi])
            old = np.array([True,False])
            ok,levels = ev.directions(old,pair,pair)
            self.assertTrue(ok)
            self.assertEqual(levels,expected)
        self.assertFalse(ev.directions(old,np.array([.95,.8]),pair)[0])
        self.assertFalse(ev.directions(old,pair,np.array([.2,.05]))[0])

    def test_history(self):
        d,blocks,alt,p = miniature()
        a = ev.collect(d,blocks,alt,p,p)
        self.assertEqual(a.counts.tolist(),[2])
        self.assertTrue(a.consensus.all() and a.unopposed.all())
        row = dict(zip(ev.FIELDS["seq"],a.features[0]))
        self.assertAlmostEqual(row["fraction_changed"],2/3)
        self.assertEqual(row["add_inside"],0.)
        self.assertEqual(row["drop_inside"],1.)
        self.assertAlmostEqual(row["add_profile_mean"],.95)
        self.assertAlmostEqual(row["drop_weaker_min"],.95)
        d.group = np.array([2,2,0])
        d.sp = np.array([2,0,1])
        np.testing.assert_array_equal(a.features,ev.collect(d,blocks,alt,p,p).features)

    def test_no_decision(self):
        d,blocks,alt,p = miniature()
        unchanged = replace(alt,group=d.group.copy(),events=np.full(3,-2),replacements=0)
        z = ev.collect(d,blocks,unchanged,p,p)
        self.assertEqual(z.features.shape,(0,len(ev.FIELDS["seq"])))
        actions = ex.outcome(d,blocks,z,unchanged.events,d.called)
        self.assertEqual(ex.clean(actions).shape,(0,))

    def test_not_clean(self):
        d,blocks,alt,p = miniature()
        a = ev.collect(d,blocks,alt,p,p)
        for truth,expected in (([0,1,0],[1,0,0,1]),([1,1,0],[1,0,1,0]),
                               ([0,0,1],[0,1,0,1]),([1,0,1],[0,1,1,0])):
            cells = ex.outcome(d,blocks,a,alt.events,np.array(truth,bool))
            self.assertEqual(cells.tolist(),[expected])
            self.assertEqual(ex.clean(cells).tolist(),[expected==[1,0,0,1]])
        with self.assertRaises(ValueError):
            ex.outcome(d,blocks,replace(a,counts=np.array([1])),alt.events,d.called)
        with self.assertRaises(ValueError):
            ex.clean(np.zeros((1,4),int))

    def test_wrong_input(self):
        d,blocks,alt,p = miniature()
        for q in (p[1:],p+1.,p*np.nan):
            with self.assertRaises(ValueError):
                ev.collect(d,blocks,alt,p,q)
        with self.assertRaises(ValueError):
            ev.collect(d,blocks,replace(alt,events=np.array([-2,0,-1])),p,p)
        with self.assertRaises(ValueError):
            ev.collect(d,blocks,alt,p,p,z=d.z[:1])
        with self.assertRaises(ValueError):
            replace(ev.collect(d,blocks,alt,p,p),consensus=np.array([[0,1,1]],bool)).validate("seq")
