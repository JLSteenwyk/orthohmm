import unittest
import numpy as np

from test_search_replay import tiny
from search_replay import pack,calibrate,exhaustive
from witness_graph import graph,Observed
from witness_features import anchors
from remote_dense import complete,requests,lookup,augment,ADDITIONS


class Completion(unittest.TestCase):
    def test_verified(self):
        parts = tiny()
        db = pack(parts)
        raw = exhaustive(db,1)
        sig = calibrate(raw,db,parts)==3
        norm = raw/np.sqrt(db.lengths.astype(float)[:,None]*db.lengths[None,:])
        n = len(db.ids)
        sp = np.repeat(np.arange(3,dtype=np.int32),3)
        take = sig&np.triu(np.ones_like(sig))
        i,j = np.nonzero(take)
        h = graph(sp,i,j,norm[take])
        block = np.zeros(n,np.int32)
        ok = np.ones(1,np.bool_)
        new,k,full,add = complete(h,db,block,ok,1)
        self.assertEqual(len(k),n*(n-1))
        np.testing.assert_array_equal(full,norm.ravel()[k])
        np.testing.assert_array_equal(add.raw,raw.ravel()[add.pairs])
        np.testing.assert_array_equal(add.significant,sig.ravel()[add.pairs])
        np.testing.assert_array_equal(lookup(new,k),np.where(sig,norm,0.).ravel()[k])
        np.testing.assert_array_equal(lookup(h,k),np.where(take,norm,0.).ravel()[k])
        obs = Observed(db.ids,h,db.lengths,block,np.arange(n),np.arange(n))
        bg = anchors(new,block)
        x,y = np.nonzero(np.triu(sp[:,None]!=sp,1))
        result = augment(obs,new,k,full,x,y,bg)
        self.assertEqual(result.shape,(len(x),len(ADDITIONS)))
        np.testing.assert_array_equal(result,augment(obs,new,k,full,y,x,bg))

    def test_partition(self):
        labels = np.array([0,0,1,1,2,2,2])
        self.assertEqual(list(requests(labels,[True,False,True])),[1,33,34,41])
        self.assertFalse(len(requests(labels,[False]*3)))


if __name__=="__main__":
    unittest.main()
