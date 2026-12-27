from types import SimpleNamespace
import json

import numpy as np
import pytest

from orthohmm.search.profile import build_profiles_batch
from lookup_worker import profile, Check


def subject():
    return SimpleNamespace(num_sequences=2,flat_sequences=np.arange(256,dtype=np.uint8),
                           lengths=np.array([7,249],np.int32),offsets=np.array([0,7],np.int64))


@pytest.mark.parametrize("gaps",[(-12,-3),(-8,-1),(-10,-5)])
def test_all_residue_codes(gaps):
    seq = subject()
    mat = np.arange(400).astype(np.int8).reshape((20,20))
    a = profile(seq,mat,None,*gaps)
    b = build_profiles_batch(seq,mat,None,*gaps)
    for x,y in zip(a,b,strict=True):
        assert x.dtype==y.dtype and x.flags.c_contiguous and np.array_equal(x,y)
    assert not a[0][20:].any()


@pytest.mark.parametrize("which",["query","emissions","none"])
def test_state_is_checked_before_acceptance(tmp_path,which):
    from orthohmm.search import engine
    q,d = subject(),subject()
    mat = np.arange(400).astype(np.int8).reshape((20,20))
    def score(query,*args):
        engine.build_profiles_batch(query,mat,None)
        return 5
    monitor = Check(score,tmp_path)
    args = q,d,"matrix",4,np.array([256,256]),None
    assert monitor.block(*args)==5
    if which=="query":
        q.flat_sequences[0]+=1
    if which=="emissions":
        next(iter(monitor.expected.values()))["outputs"].clear()
    if which=="none":
        assert monitor.block(*args)==5
    else:
        with pytest.raises(ValueError,match="Changed"):
            monitor.block(*args)
    assert len(json.loads((tmp_path/"lookup-1.json").read_text())["profiles"])==1
