from types import SimpleNamespace as NS
import unittest
import numpy as np

import shift_audit as study


class AuditTests(unittest.TestCase):
    def test_length(self):
        a = np.array([70,75,90,100])
        x,y = np.arange(4),np.full(4,3)
        self.assertEqual(study.length_class(a,x,y).tolist(),["lt75","75_90","ge90","ge90"])
        np.testing.assert_array_equal(study.length_class(a,x,y),study.length_class(a,y,x))

    def test_bins(self):
        p = np.array([0.,.01,.35,.99,1.])
        self.assertEqual(study.score_bins(p).tolist(),[0,1,3,7,7])
        with self.assertRaises(ValueError):
            study.score_bins(np.array([np.nan]))
        y = np.array([True,False,True,True,False])
        c = NS(mode="seq",called=p>.2)
        data = list(study.calibration(c,p,y,~y))
        counts = study.aggregate(data+data)
        self.assertEqual(sum(v["pairs"] for v in counts),10)
        self.assertEqual(sum(v["positive"] for v in counts),6)
        self.assertEqual(sum(v["orthologs"] for v in counts),4)
        self.assertAlmostEqual(sum(v["pairs"]*v["brier"] for v in counts),2*sum((p-y)**2))

    def test_rollback(self):
        scope = NS(wide=np.array([1,1,0,2,3]),wide_ok=np.ones(4,bool))
        d = NS(scopes=scope,tasks=NS(x=np.arange(5)))
        masks = study.old.outcomes(np.array([1,1,0,0,0],bool),np.array([0,0,1,1,0],bool),
                                    np.array([1,0,1,0,0],bool),np.ones(5))
        self.assertEqual(study.per_block(d,masks).tolist(),
                         ["both","both","only_benefit","only_damage","unchanged"])
