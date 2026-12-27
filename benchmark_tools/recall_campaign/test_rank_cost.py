import numpy as np
import pytest
import rank_cost as probe


def test_bins():
    with pytest.raises(ValueError):
        list(probe.targets([1]*9))
    bins = list(probe.targets([10]*12))
    assert bins[:3] == [(0,1,2), (1,3,2), (2,4,1)]
    assert sum(n for _,_,n in bins)==12
    assert [j for _,j,_ in probe.targets(range(10,0,-1))] == list(range(9,-1,-1))


def test_repack():
    n = 65
    lens = np.arange(1,n+1,dtype=np.int32)
    offsets = np.cumsum(lens)-lens
    seqs = probe.search.SpeciesSequences("all", list(map(str, range(n))),
        np.repeat(np.arange(n,dtype=np.uint8),lens), offsets, lens)
    subset = probe.sample(seqs)
    assert subset.ids==["0", "32", "64"]
    assert subset.lengths.dtype==np.int32 and list(subset.offsets)==[0,1,34]
    assert np.array_equal(subset.flat_sequences, np.repeat([0,32,64], [1,33,65]))


@pytest.mark.parametrize("field", ["x", "y", "rank", "score", "support"])
def test_rank_comparison(field):
    d = dict(x=np.array([1,1,0]), y=np.array([5,6,7]), rank=np.array([1,2,1]),
             score=np.array([.55,.66,.77]), support=np.ones((3,3),int))
    subset = {k:v[:1].copy() for k,v in d.items()}
    mask = np.array([False,True])
    assert probe.compare(d,mask,subset)==1
    subset[field][0] += 1
    with pytest.raises(ValueError):
        probe.compare(d,mask,subset)


def test_only_variable_work_scaled():
    p = probe.projections(3,32,10,3,1)
    assert p==dict(estimated_index=30, estimated_rank=288, estimated_hmm=96, estimated_cpu=414)
