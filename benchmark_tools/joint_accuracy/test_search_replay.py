"""Independent single-species API comparisons with native banded scoring."""
import unittest

import numpy as np

import search_replay as audit


def tiny():
    rng = np.random.default_rng(31)
    seq = rng.integers(0,20,size=150,dtype=np.uint8)
    items = []
    for i in range(3):
        parts = [seq[i:].copy(),rng.integers(0,20,size=97+i,dtype=np.uint8),seq[::-1][:130].copy()]
        parts[0][15::11] = i
        ids = [str(i*3+j) for j in range(len(parts))]
        length = np.array([len(k) for k in parts],np.int32)
        items.append(audit.SpeciesSequences(str(i),ids,np.concatenate(parts),length.cumsum()-length,length))
    return items


class NativeSearch(unittest.TestCase):
    def test_sharing(self):
        a,b,c = tiny()
        db = audit.pack([a,b,c])
        reordered = audit.pack([c,a])
        np.testing.assert_array_equal(audit.match(reordered,db),[6,7,8,0,1,2])
        reordered.flat_sequences[0]=42
        with self.assertRaises(ValueError):
            audit.match(reordered,db)
        with self.assertRaises(ValueError):
            audit.pack([a,a])

    def test_replay(self):
        parts = tiny()
        db = audit.pack(parts)
        raw = audit.exhaustive(db,1,batch=4)
        np.testing.assert_array_equal(raw,audit.exhaustive(db,1,batch=9))
        cand = audit.nominate(parts,1)
        sig = audit.calibrate(raw,db,parts)
        for i,q in enumerate(parts):
            for j,t in enumerate(parts):
                original = audit.engine.search_species_pair_indexed(q,t,audit.MATRIX,
                        band_width=64,kmer_k=4,max_candidates_per_query=100,n_threads=1)
                a,b = original.query_indices,original.target_indices
                expected = set(zip(a,b))
                inside = cand[3*i:3*i+3,3*j:3*j+3]
                self.assertEqual(expected,set(zip(*np.nonzero(inside))))
                value = raw[a+3*i,b+3*j]/np.sqrt(q.lengths[a].astype(float)*t.lengths[b])
                np.testing.assert_array_equal(value,original.scores)
                np.testing.assert_array_equal(sig[a+3*i,b+3*j],
                          sum((original.evalues<m).astype(int) for m in audit.THRESHOLDS))


if __name__=="__main__":
    unittest.main()
