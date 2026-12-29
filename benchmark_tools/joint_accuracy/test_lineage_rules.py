import unittest
from pathlib import Path

import numpy as np

import lineage_project as study
from lineage_project import rules
from test_scope_examples import miniature


def grade(sp, before, after, similarity=None, background=None, old=None, new=None):
    sp, g, h = map(np.asarray, (sp, before, after))
    eligible = sp[:, None] != sp[None, :]
    def calls(a):
        return eligible & (a[:, None] == a[None, :])
    empty = np.zeros_like(eligible, dtype=float)
    return rules.classify(sp, g, h, calls(g) if old is None else old,
                          calls(h) if new is None else new,
                          empty if similarity is None else similarity,
                          empty if background is None else background)


class Support(unittest.TestCase):
    def test_contract(self):
        self.assertIn("lineage_rules.py", study.driver())
        for mode, expected in (("seq",44),("phy",62)):
            files = study.paths(Path("."), mode)
            self.assertEqual(len(files), len(set(files)))
            grid = rules.policies(mode)
            self.assertEqual(len(grid), expected)
            self.assertEqual(sum(bool(r["add"] and r["drop"]) for r in grid.values()),
                             32 if mode == "seq" else 48)
        with self.assertRaises(ValueError):
            rules.policies("both")

    def test_join(self):
        joined = [4]*4
        self.assertEqual(grade([1,2,3,4], [0,0,1,1], joined), (3,0))
        self.assertEqual(grade([1,1,3,4], [0,0,1,1], joined), (2,0))
        self.assertEqual(grade([1,2,1,4], [0,0,1,1], joined), (0,0))
        self.assertEqual(grade([1,2,3,3], [0,1,2,2], [4,4,5,5]), (3,0))
        restricted = ~np.eye(4, dtype=bool)
        restricted[0,2] = restricted[2,0] = False
        self.assertEqual(grade([1,2,3,4], [0,0,1,1], joined, new=restricted), (1,0))
        self.assertEqual(grade([1,2,3,4], joined, [0,0,1,1], old=restricted), (0,0))

    def test_veto(self):
        self.assertEqual(grade([1,2,3], [0,0,1], [2,3,2]), (0,0))
        sp = np.tile(np.arange(3), 2)
        new = (sp[:,None]!=sp[None,:]) & np.kron(np.eye(2, dtype=bool), np.ones((3,3),bool))
        new[0,1] = new[1,0] = False
        self.assertEqual(grade(sp, [0]*6, [0]*3+[1]*3, new=new), (0,0))
        self.assertEqual(grade([1,1,2,3], [0]*4, [0,1,1,0]), (0,0))
        with self.assertRaises(ValueError):
            grade([1,2], [0,0], [1,1])

    def test_witness(self):
        sp = np.array([0,1,0,1,2])
        prev, next_ = np.zeros(5), np.array([0,0,1,1,1])
        sim = np.zeros((5,5))
        def assign(i,j,value):
            sim[i,j] = sim[j,i] = value
        bg = np.array([[0,.5,.3],[.5,0,.8],[.3,.8,0]])[np.ix_(sp,sp)]
        assign(0,1,.8)
        assign(2,3,.6)
        assign(0,3,.6)
        self.assertEqual(grade(sp, prev, next_, sim, bg), (0,1))
        assign(0,3,-1.)
        self.assertEqual(grade(sp, prev, next_, sim, bg), (0,3))
        bg[4,:4] = bg[:4,4] = .2
        self.assertEqual(grade(sp, prev, next_, sim, bg), (0,4))
        bg[4,:4] = bg[:4,4] = .75
        self.assertEqual(grade(sp, prev, next_, sim, bg), (0,2))
        bg[4,:4] = bg[:4,4] = -1.
        self.assertEqual(grade(sp, prev, next_, sim, bg), (0,2))
        bg[0,4] = bg[4,0] = .3
        with self.assertRaises(ValueError):
            grade(sp, prev, next_, sim, bg)

    def test_multicopy(self):
        sp = np.array([2,1,1,2,1,3,4])
        a, b = np.zeros(7), np.array([1,1,1,2,2,2,2])
        sim = np.zeros((7,7))
        sim[0,2] = sim[2,0] = .9
        sim[3,4] = sim[4,3] = .6
        sim[0,4] = sim[4,0] = .4
        bg = (sp[:,None]!=sp[None,:])*.4
        for i in [np.arange(7), np.arange(7)[::-1], np.array([4,0,5,1,6,2,3])]:
            take = np.ix_(i,i)
            self.assertEqual(grade(sp[i], a[i], b[i], sim[take], bg[take]), (0,4))
        sim[3,1] = sim[1,3] = .8
        self.assertEqual(grade(sp, a, b, sim, bg), (0,1))
        self.assertEqual(grade(sp, a, [1,1,1,2,2,3,3], sim, bg), (0,0))

    def test_both_solvers(self):
        d, blocks, alt, p = miniature()
        alt.group[:] = 3
        alt.events[:] = 0
        p[:] = .9
        ev = rules.evidence.collect(d, blocks, alt, p, p)
        plan = dict(t=.5, b=0.)
        for q, same in ((p,1), (1-p,0)):
            levels = rules.collect(d, blocks, alt, ev, plan, p, q, d.z)
            self.assertEqual(levels.tolist(), [[3,0,same]])

    def test_direction(self):
        z = np.array([[2,0,1],[3,0,0],[0,4,1],[0,2,0],[0,0,1]], dtype=np.int8)
        grid = rules.policies("phy")
        def selected(k):
            return np.flatnonzero(rules.select(z, grid[k])).tolist()
        self.assertEqual(selected("PA_H"), [0,2,3])
        self.assertEqual(selected("S_HA"), [1,2])
        self.assertEqual(selected("C_none"), [0,1])
        self.assertEqual(selected("none_Q"), [2])
        with self.assertRaises(ValueError):
            rules.select(z, dict(grid["C_none"], add="S"))
        with self.assertRaises(ValueError):
            rules.select(np.ones_like(z), grid["C_none"])
