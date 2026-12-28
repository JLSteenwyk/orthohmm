import unittest

import numpy as np

import stress_readback as review
import transfer_logic as logic
import transfer_scores as evaluate
from test_ancestry_truth import constructed
from test_effects import example


def labeled(mode):
    obs = constructed(mode)
    obs.case.origins.update({g:(i//2,0) for i,g in enumerate(obs.names)})
    obs.case.kinds.update({g:"mixed" if i<3 else "single" for i,g in enumerate(obs.names)})
    if mode=="phy":
        obs.design.guide = np.array([0]+list(range(9,16))),np.arange(1,9)
    return obs


class Readback(unittest.TestCase):
    def test_witness(self):
        for mode in ("seq","phy"):
            obs = labeled(mode)
            d = obs.design
            x,y = d.tasks
            groups = np.array([0,0,1,1,2,2,3,3,3])
            choice = dict(mode=mode,stage="J015",method="sparse",scope="linked",t=.5,b=0.)
            p = (groups[x]==groups[y]).astype(float)
            out,stats = logic.apply(d,choice,p)
            out.update(sp=d.sp,x=x,y=y,prior_group=d.group,called=d.called)
            if mode=="phy":
                out.update(left=d.guide[0],right=d.guide[1])
            r = evaluate.compare(obs,out)
            self.assertGreater(r["d_precision"],0)
            self.assertGreaterEqual(r["d_recall"],0.)
            self.assertEqual(r["tp"],len(obs.truth))
            self.assertEqual(stats["edits"],1)
            with self.assertRaises(ValueError):
                evaluate.compare(obs,dict(out,added=np.array([0])))
            with self.assertRaises(ValueError):
                evaluate.compare(obs,dict(out,events=np.full(len(x),-2)))
            if mode=="phy":
                idx = np.flatnonzero(out["events"]>=0)[0]
                out["events"][idx]+=2
                with self.assertRaises(ValueError):
                    evaluate.compare(obs,out)

    def test_simple_readback(self):
        for mode in ("seq","phy"):
            obs,_ = example(mode)
            d = obs.design
            choice = dict(mode=mode,stage="J006",cut=.5,join=.98)
            p = np.array([1.,.4,.1,1.,.97,.97,.93,.98])
            out,_ = logic.apply(d,choice,p)
            out.update(sp=d.sp,prior_group=d.group)
            actual = evaluate.rebuild(obs,out)
            self.assertGreater(len(actual[2]),0)
            with self.assertRaises(ValueError):
                evaluate.rebuild(obs,dict(out,prior_group=d.group+2))

    def test_strict_panels(self):
        stats = dict.fromkeys(review.METRICS+review.gates.DELTAS,.004)
        stats.update(dict.fromkeys(("tp","fp","fn","prior_fp","prior_fn",
                                    "added_tp","lost_tp","added_fp","removed_fp"),1))
        def row(k):
            spec = review.trials.sh.design(k)
            return dict(key=k,view="stress",scale=spec["rate"],taxa=spec["taxa"],
                        model=spec["model"],mode="phy",**stats)
        rows = [row(k) for k in review.KEYS]
        self.assertEqual(review.decision(rows)[0]["status"],"review")
        with self.assertRaises(ValueError):
            review.decision(rows[:7])
        rows[1]["d_precision"] = -.013
        self.assertGreater(review.decision(rows)[0]["d_precision"],0)
        self.assertEqual(review.decision(rows)[0]["status"],"reject")
        with self.assertRaises(ValueError):
            review.decision([dict(r,scale=.42) for r in rows])
