import unittest
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

import relationship_fit as f


class RelationshipFit(unittest.TestCase):
    def test_nested_metadata(self):
        self.assertIn("relationship_fit.py",f.driver())
        for i in range(4):
            for m in ("seq","phy"):
                r = f.metadata(i,m)
                self.assertEqual(set(r["train"]),set(r["route"]))
                self.assertFalse(set(r["test"])&set(r["route"]))
                self.assertEqual(len(r["fields"]),len(set(r["fields"])))
                self.assertEqual(r["sets"]["combined"],len(r["fields"]))
                self.assertEqual(r["sets"]["relational"],len(f.rel.RELATIONS[m]))
                self.assertEqual(len(f.paths(Path("/tmp"),i,m)),24)
        with self.assertRaises(ValueError):
            f.collection(None,{},("D1",),"seq")

    def test_assembled_inputs(self):
        m = "seq"
        z = np.random.default_rng(1).random((3,len(f.cases.FIELDS[m])),np.float32)
        y,c = np.array([True,False,True]),np.array([False,True,True])
        d = SimpleNamespace(key="D1",view="intact",sp=np.arange(3),called=c,
                            guide=(),mode=m,z=z[:,:-24])
        x,y2 = np.triu_indices(3,1)
        b = f.rel.profile.assignment.Block(d.sp,np.arange(3),x,y2)
        p = np.array([.3,.7,.88])
        item = f.mix.Example("D1","intact",z,y,np.zeros(3),c)
        with patch.object(f.rel.profile.assignment,"prepare",return_value=[b]):
            trained = f.inputs(d,item,p)
            changed = f.inputs(d,replace(item,y=~y),p)
        self.assertIs(trained.y,y)
        np.testing.assert_array_equal(trained.z,changed.z)
        np.testing.assert_array_equal(trained.z[:,f.rel.SETS[m]["relational"]:],z)
        for bad in (replace(item,key="U1"),replace(item,called=~c),replace(item,z=z+1.)):
            with self.assertRaises(ValueError):
                f.inputs(d,bad,p)
