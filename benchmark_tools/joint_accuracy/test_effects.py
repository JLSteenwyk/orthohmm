import unittest
import numpy as np

from test_project import sample
from joint_effects import Counter,verify_projection,member
from joint_scores import Case,measures,grouped,changes
from witness_cases import Scored,encode_pairs
from witness_project import project


def example(mode):
    d = sample()
    d.mode = mode
    names = list("abcdefghi")
    owners = dict(zip(names,range(9)))
    truth = set(map(tuple,["ab","cd","ef","gh","hi"]))
    groups = dict(zip(names,d.group))
    called = grouped(groups,owners)
    if mode=="phy":
        called.remove(("g","i"))
    status = measures(called,truth,owners)
    return Scored(d,np.ones(len(d.tasks.x),np.bool_),names,
                  encode_pairs(truth,names),encode_pairs(called,names),
                  np.arange(9)<3,np.arange(9)!=2,{},status,
                  Case(owners,{}, {},truth)),called


class Effects(unittest.TestCase):
    def test_masks(self):
        self.assertEqual(list(member(np.arange(7),np.array([2,4,5]))),
                         [False,False,True,False,True,True,False])
        self.assertFalse(member(np.arange(3),np.empty(0)).any())

    def test_scope(self):
        for mode in ("seq","phy"):
            obs,_ = example(mode)
            a = Counter(obs).scope_limits()
            self.assertEqual(a["possible_add_tp"],2)
            self.assertEqual(a["possible_cut_fp"],2)
            self.assertEqual(a["outside_fn"],0)
            self.assertEqual(a["outside_fp"],int(mode=="seq"))
            self.assertEqual(a["ceiling_r"],1.)

    def test_vs_literal(self):
        rng = np.random.default_rng(457)
        for mode in ("seq","phy"):
            obs,called = example(mode)
            d,case = obs.design,obs.case
            count = Counter(obs)
            for _ in range(6):
                p = rng.choice([.2,.4,.8,.95,.995,1.],size=len(d.tasks.x))
                for action in project(d,p):
                    report = count.score(action,check=True)
                    groups = dict(zip(obs.names,action.groups))
                    expected = grouped(groups,case.owners)
                    if mode=="phy":
                        expected.remove(("g","i"))
                    score = measures(expected,case.truth,case.owners)
                    effect = changes(called,expected,case.truth)
                    for k in ("tp","fp","fn","precision","recall","f1"):
                        self.assertEqual(report[k],score[k])
                    for k in ("added_tp","added_fp","lost_tp","removed_fp"):
                        self.assertEqual(report[k],effect[k])
                    self.assertEqual(report["shared_recall"],len({pair for pair in expected & case.truth
                                                    if "c" not in pair})/4)

    def test_reject(self):
        obs,_ = example("phy")
        e = np.empty(0,np.int64)
        with self.assertRaises(ValueError):
            Counter(obs).compare(obs.calls,e)
        with self.assertRaises(ValueError):
            Counter(obs).compare(e,np.array([5]))
        with self.assertRaises(ValueError):
            verify_projection(obs,obs.design.group,np.array([6*9+8]),e)
        obs.status["tp"]+=1
        with self.assertRaises(ValueError):
            Counter(obs)


if __name__=="__main__":
    unittest.main()
