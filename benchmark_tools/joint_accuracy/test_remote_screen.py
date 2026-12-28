import unittest
import numpy as np

from test_search_replay import tiny
from test_witness import example
import search_replay as replay
from remote_screen import (PRIMARY,SCREENS,both_directions,expand,name,neighbors,nominate,
                           packed,representatives,score,screen)


class Retrieval(unittest.TestCase):
    def test_subset(self):
        species = tiny()
        db = replay.pack(species)
        raw = replay.exhaustive(db,1)
        strong = replay.calibrate(raw,db,species)==3
        sp = np.repeat(np.arange(3),3)
        codes = np.array([1,2,3,5,6,12,21,61],np.int64)
        keys = both_directions(codes,9)
        result = score(db,sp,keys)
        np.testing.assert_array_equal(result.raw,raw.ravel()[keys])
        np.testing.assert_array_equal(result.significant,strong.ravel()[keys])
        np.testing.assert_array_equal(nominate(result,codes,9),codes[(strong|strong.T).ravel()[codes]])
        with self.assertRaises(ValueError):
            result.subset(np.array([0]))
        with self.assertRaises(ValueError):
            score(db,sp,np.array([2,1]))
        with self.assertRaises(ValueError):
            both_directions(np.array([0]),9)
        with self.assertRaises(ValueError):
            both_directions(np.array([58]),9)
        self.assertEqual(len(score(db,sp,np.empty(0,np.int64)).raw),0)

    def test_members(self):
        obs = example()
        rng = np.random.default_rng(51)
        seqs = [rng.integers(0,20,100,dtype=np.uint8) for _ in obs.names]
        seqs[3] = seqs[2]
        seqs[1] = seqs[1][:15]
        # A 2:1 bimodal pair has no representative within the median interval.
        g = obs.group.copy()
        g[6],g[7]=1,1
        seqs[6],seqs[7]=seqs[6][:10],seqs[7]
        db = packed(obs.names,seqs)
        a,b = representatives(db,obs.graph,g)
        self.assertFalse(set(a)&set(b))
        self.assertEqual(len(set(g[a])),len(a))
        self.assertNotIn(1,set(a)|set(b))
        self.assertNotIn(6,set(a)|set(b))
        self.assertEqual(len(a),9)
        self.assertEqual(len(b),9)
        for i,j in zip(a,b):
            self.assertEqual(g[i],g[j])
            self.assertFalse(np.array_equal(seqs[i],seqs[j]))

    def test_sharing(self):
        obs = example()
        rng = np.random.default_rng(225)
        seqs = [rng.integers(0,20,100,dtype=np.uint8) for _ in obs.names]
        db = packed(obs.names,seqs)
        all_codes,_ = screen(db,obs.graph,obs.group)
        primary,_ = screen(db,obs.graph,obs.group,recipes=[PRIMARY])
        self.assertEqual(len(all_codes),16)
        np.testing.assert_array_equal(all_codes[name(PRIMARY)],primary[name(PRIMARY)])
        for k in SCREENS:
            ix = np.arange(len(obs.names),dtype=np.int32)
            a,p = neighbors(ix,db,obs.group,k,24,1)
            b,_ = neighbors(ix,db,obs.group,k,8,1)
            np.testing.assert_array_equal(a[p<8],b)

    def test_overflow(self):
        ids = np.arange(230)
        labels = ids//100
        wide,valid,overflow = expand(labels,np.array([100,100*230+200]),ids%10)
        np.testing.assert_array_equal(wide,labels)
        self.assertTrue(valid.all())
        self.assertEqual(overflow,1)
        wide,_,overflow = expand(labels,np.array([100]),ids%10)
        self.assertEqual(overflow,0)
        self.assertEqual(len(set(wide)),2)


if __name__=="__main__":
    unittest.main()
