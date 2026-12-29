import unittest
from dataclasses import replace

import numpy as np

import exterior_project as run
from exterior_project import rule
from test_scope_examples import miniature


class Exterior(unittest.TestCase):
    def test_span(self):
        sp = np.array([1,2,2,1,0])
        before, after = np.zeros(5), np.array([1,1,2,2,2])
        for t,outside,complete in ((.5,False,True),(.5001,True,True),(.2,False,True),(-1.,False,False)):
            z = np.array([[0,.6,t],[.6,0,.5],[t,.5,0]])[np.ix_(sp,sp)]
            for i in (np.arange(5),np.array([1,3,4,0,2])):
                self.assertEqual(rule.covered(sp[i],before[i],after[i],z[np.ix_(i,i)]),
                                 (True,complete,outside))
        self.assertFalse(rule.covered(sp,before,np.array([0,1,1,0,1]),z)[0])
        z[1,4] = .2
        with self.assertRaises(ValueError):
            rule.covered(sp,before,after,z)

    def test_grid(self):
        self.assertIn("exterior_rule.py",run.driver())
        self.assertEqual(len(rule.policies()),24)
        self.assertEqual(len(rule.policies(True)),48)
        z = np.zeros((3,10),bool)
        z[:,[rule.SPLIT,rule.READY,rule.UNOPPOSED]] = True
        z[1,rule.OUTSIDE] = True
        z[2,rule.READY] = False
        grid = rule.policies(True)
        self.assertEqual(rule.decision(z,grid["95_plain_all"]).tolist(),[True,False,False])
        ignore = grid["ignore_95_plain_all"]
        self.assertEqual(rule.decision(z,ignore,diagnostics=True).tolist(),[True,True,False])
        with self.assertRaises(ValueError):
            rule.decision(z,ignore)
        self.assertFalse(rule.decision(z,grid["80_plain_all"]).any())

    def test_partial_scores(self):
        d,b,alt,p = miniature()
        q = np.array([.61,.14,.2])
        def selected():
            ev = rule.evidence.collect(d,b,alt,p,q)
            z = rule.evidence_rows(d,b,alt,ev,p,q,d.z)
            return [name for name,spec in rule.policies().items() if rule.decision(z,spec)[0]]
        self.assertEqual(len(selected()),8)
        q[0] = .95
        self.assertFalse(selected())
        q[:] = p
        self.assertEqual(len(selected()),24)
        d.mode = "phy"
        with self.assertRaises(ValueError):
            rule.evidence_rows(d,b,alt,None,p,q,d.z)

    def test_no_bypass(self):
        d,b,alt,p = miniature()
        d.group[:] = np.arange(3)
        d.called[:] = False
        alt = replace(alt,events=np.array([-1,0,-1]))
        p[1] = .05
        ev = rule.evidence.collect(d,b,alt,p,p)
        z = rule.evidence_rows(d,b,alt,ev,p,p,d.z)
        self.assertTrue(z[0,rule.JOIN])
        for name,policy in rule.policies().items():
            self.assertEqual(bool(rule.decision(z,policy)[0]),"plain" in name)
