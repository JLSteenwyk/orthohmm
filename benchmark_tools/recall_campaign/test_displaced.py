import numpy as np
import pytest

import displaced as d


def batch(pieces):
    lengths=np.asarray([len(v) for v in pieces],np.int32)
    return d.engine.SpeciesSequences("test",list(range(len(pieces))),np.concatenate(pieces),
                                    lengths.cumsum(dtype=np.int64)-lengths,lengths)


def candidates(a,b,cycle):
    q,t=batch([a]),batch([b])
    return d.nominate(q.flat_sequences,q.offsets,q.lengths,t.flat_sequences,t.offsets,t.lengths,
                      np.array([0],np.int32),np.array([0,1],np.int64),np.ones(1,bool),cycle)[0]


@pytest.mark.parametrize("length,displacement",[(300,78),(351,184),(611,450)])
def test_detect_unknown_phase(length,displacement):
    a=np.random.default_rng(15).integers(0,20,length,np.uint8)
    b=np.roll(a,displacement)
    assert candidates(a,b,True)==displacement
    assert candidates(b,a,True)==length-displacement
    shifted=d.roll(b,np.array([0]),np.array([length]),np.array([0]),np.array([displacement]))
    assert np.array_equal(shifted,a)
    assert candidates(a,a,True)==0


def test_single_support_not_circular_or_low_complexity():
    a=np.random.default_rng(42).integers(0,20,300,np.uint8)
    b=np.r_[np.full(112,20,np.uint8),a[:188]]
    assert candidates(a,b,True)==0 and candidates(a,b,False)==112
    for aa in (0,19,20):
        repeat=np.full(900,aa,np.uint8)
        assert candidates(repeat,repeat,True)==0
    assert candidates(a,np.r_[np.full(64,20,np.uint8),a[:-64]],False)==0
    # The wrapped segment is at -236, not +64. A single displaced
    # segment suffices for an offset retry but not a cyclic one.
    assert candidates(a,np.roll(a,64),False)==64
    assert candidates(a,np.roll(a,64),True)==0


@pytest.mark.parametrize("cycle",[False,True])
def test_retry_unchanged_scores_and_packed_target(cycle):
    rng=np.random.default_rng(411)
    x,y=rng.integers(0,20,(2,321),np.uint8)
    q,t=batch([x,y]),batch([x,y,np.roll(x,131),np.roll(y,189)])
    mat="BLOSUM62"
    args=(q,t,np.arange(4,dtype=np.int32)[[0,2,1,3]],np.array([0,2,4],np.int64),
          d.engine.get_matrix(mat),d.engine.get_background_freqs(mat),*d.engine.get_ka_params(mat),64,1)
    initial=d.SCORE(*args,use_gpu=False)
    stats=[]
    group=d.evaluate(*args,cycle=cycle,stats=stats)
    keep=initial.evalues<1e-4
    assert list(keep)==[True,False,True,False] and stats==[2]
    assert np.array_equal(group.scores[keep],initial.scores[keep])
    assert np.array_equal(group.evalues[keep],initial.evalues[keep])
    assert np.all(group.evalues<1e-4)
    if cycle:
        assert np.array_equal(group.scores[~keep],group.scores[keep])
    else:
        assert np.all(group.scores[~keep]<group.scores[keep])
