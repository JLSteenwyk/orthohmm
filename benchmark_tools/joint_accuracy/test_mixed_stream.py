from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np

import mixed_stream as stream
import mixed_stream_check as audit
from test_mixed_apply import constant
from test_proposals import design


class StreamTests(unittest.TestCase):
    def test_capacity(self):
        sp = np.array([1,1,3,1,2,4,2,2,3])
        p = SimpleNamespace(wide=np.arange(9)//3,wide_ok=np.array([True,True,False]))
        self.assertEqual(5,stream.capacity(p,sp))
        p.wide_ok[:] = False
        self.assertEqual(0,stream.capacity(p,sp))

    def test_changes(self):
        pairs = stream.batch.ancestry.Interactions(np.array([1,0,0,0]),np.array([3,1,2,3]))
        prior = np.array([False,True,False,True])
        add,drop = stream.changes(pairs,prior,np.array([5,-1,4,-2]),4)
        np.testing.assert_array_equal(add,[2,7])
        np.testing.assert_array_equal(drop,[1])
        pairs.x[0] = 0
        pairs.y[0] = 2
        with self.assertRaises(ValueError):
            stream.changes(pairs,prior,np.array([5,-1,4,-2]),4)

    def test_incomplete(self):
        with self.assertRaises(ValueError):
            audit.identical({"a":[]},{})
        with self.assertRaises(ValueError):
            audit.identical({"a":np.arange(3)},{"a":np.arange(2)})
        with self.assertRaises(ValueError):
            audit.folder_for(None,"phy","T0","stress")

    def test_both(self):
        for guide in [(),([0,2,4],[1,3,5])]:
            d = design([0,1,2,3],[0,0,1,1],*guide)
            d.z = np.zeros((len(d.called),len(stream.batch.dense.FIELDS[d.mode])),np.float32)
            record = stream.apply.risk.policies(d.mode)["profile_cautious_g00"]
            fields = audit.replay.lock.structure(record)["fields"]
            bank = SimpleNamespace(complete=lambda:None) if guide else None
            state = SimpleNamespace(g=d.group,sp=d.sp,mode=d.mode,part=d.scopes,
                    nominations=0,completion=0,bank=bank,tree=d.guide)
            h = stream.batch.assignment.prepare(d,"linked")
            for val in (-5.,5.):
                settings = record,{"profile":constant(val)},fields
                with patch.object(stream,"evidence",return_value=(d,h,d.z)):
                    data,info = stream.predict(state,settings,limit=2)
                    reference,counts = stream.apply.evaluate(d,settings)
                    audit.identical(data,reference)
                    self.assertEqual(info["edits"],1)
                    self.assertEqual(info["batches"],1)
                    self.assertEqual(counts["edits"],1)
                    wrong = "seq" if d.mode=="phy" else "phy"
                    with self.assertRaises(ValueError):
                        stream.predict(state,(dict(record,mode=wrong),{},fields))
                    bad = SimpleNamespace(**dict(vars(state),tree=() if guide else (0,1)))
                    with self.assertRaisesRegex(ValueError,"phylogenetic"):
                        stream.predict(bad,settings)
