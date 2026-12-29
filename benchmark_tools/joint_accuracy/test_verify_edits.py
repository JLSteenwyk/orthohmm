import unittest
import numpy as np
import mixed_apply
import mixed_lock
from test_mixed_apply import constant
from test_proposals import design
import verify_edits as v


def case(phy=False, score=5):
    guide = ([0,2,4],[1,3,5]) if phy else ()
    d = design([0,1,2,3],[0,0,1,1],*guide)
    d.z = np.zeros((len(d.called),len(mixed_apply.contrast.dense.FIELDS[d.mode])),np.float32)
    record = mixed_apply.risk.policies(d.mode)["profile_cautious_g00"]
    fields = mixed_lock.structure(record)["fields"]
    data,_ = mixed_apply.evaluate(d,(record,{"profile":constant(score)},fields))
    data.update(scope=d.scopes.wide,eligible=d.scopes.wide_ok)
    orig = v.Source(d.sp,d.group,d.source,d.code()[d.called] if phy else None,d.guide)
    return orig,{k:a.copy() for k,a in data.items()}


class Changes(unittest.TestCase):
    def test_merge_and_split(self):
        for phy in (False,True):
            for score,count in ((5,6),(-5,0)):
                before,data = case(phy,score)
                group,pairs,stats = v.result(before,data)
                self.assertEqual(len(set(group)),1 if score>0 else 4)
                self.assertEqual(stats["proposed"],count)
                self.assertEqual(stats["original"],2)
                if phy:
                    self.assertEqual(len(pairs),count)
                else:
                    self.assertIsNone(pairs)

    def test_partition_protection(self):
        for key,change in (("scope",[0,1,0,1]),("eligible",[False]),("group",[4,4,4,9]),
                           ("prior_group",[1,0,0,1]),("sp",[0,1,1,3])):
            old,data = case()
            data[key] = np.array(change)
            with self.assertRaises(ValueError):
                v.result(old,data)

    def test_illegal_records(self):
        for key,i,value in (("x",1,2),("y",1,1),("called",1,True),("probability",1,np.nan),
                           ("events",0,-2),("events",0,2),("added",0,0),("left",0,1)):
            old,data = case(True)
            data[key][i] = value
            with self.assertRaises(ValueError):
                v.result(old,data)
        old,data = case(True)
        old.pairs = old.pairs[::-1]
        with self.assertRaises(ValueError):
            v.result(old,data)

    def test_taxa(self):
        actual = v.counts_by_family(np.array([0,0,0,0,2,2,3]),np.array([1,2,2,1,1,1,1]))
        np.testing.assert_array_equal(actual,[4,0,0,0])
        with self.assertRaises(ValueError):
            v.within(np.array([1]),np.array([0,0]),np.array([1,1]))

    def test_no_eligible_blocks(self):
        old,data = case(False)
        for k in ("x","y","added","dropped","events","called","probability"):
            data[k] = data[k][:0]
        data.update(group=old.group,eligible=np.array([False]))
        new,_,stats = v.result(old,data,limit=3)
        np.testing.assert_array_equal(new,old.group)
        self.assertEqual(stats["replaced"],0)
        with self.assertRaises(ValueError):
            v.result(old,data,limit=4)
