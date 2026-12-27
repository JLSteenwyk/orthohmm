import numpy as np
import profile_inventory as p


def test_every_matrix():
    seq = np.arange(256,dtype=np.uint8)
    q = p.SpeciesSequences("test",["a","b","c"],seq,np.array([0,128,129]),
                           np.array([128,1,127],np.int32))
    for i,name in enumerate(p.matrices.MATRICES):
        ref,timing = p.paired(q,name,i)
        assert np.array_equal(ref[0][:20],p.matrices.get_matrix(name)) and not ref[0][20:].any()
        assert set(timing)=={0,1}
        assert not p.equal(ref,ref[:4])
        assert not p.equal(ref,[ref[0].view(np.uint8),*ref[1:]])
        diff = ref[0].copy()
        diff[-1,-1] = 1
        assert not p.equal(ref,[diff,*ref[1:]])
