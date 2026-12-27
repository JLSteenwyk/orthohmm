from types import SimpleNamespace as NS

import numpy as np
import pytest
from secondary_layout import layouts,material,compare


def test_repack():
    model = dict(flat=np.arange(9,dtype=np.uint8),lengths=np.array([2,4,3],np.int32),
                 ids=np.array([2,0,1]),offset=np.array([3,5,0]),genes=np.array([0,2]))
    q,db,lookup = material(model,np.array([1,0]))
    assert q.flat_sequences.tolist()==list(range(5))
    assert q.offsets.tolist()==[0,3]
    assert db.offsets.tolist()==[0,3,5] and lookup.tolist()==[1,2,0]
    for name in ("packed","reverse"):
        rows,taxa,_ = layouts(name,800,[5,2,7])
        assert sorted(taxa)==[2,5,7] and np.array_equal(np.sort(rows),np.arange(800))
    with pytest.raises(ValueError):
        layouts("different",1,[0])


def test_detect_gate_and_score():
    pending = np.array([[-1,0,1],[2,-1,-1]])
    ref = np.array([[-1,1,2],[0,-1,-1]]),np.ones((2,3)),np.array([[1,0,1],[0,1,1]])
    result = NS(query_indices=np.array([0,0,1]),target_indices=np.arange(3),candidate_count=3,
                scores=np.array([1.,1.,2.]),evalues=np.array([.0001,.00001,0.]))
    data,_,_,bad = compare(pending,ref,np.array([1,2,0]),result,np.ones(3,np.int32))
    assert (data["lost"],data["gained"],data["norm_diff"],data["eval_diff"])==(1,1,1,2)
    assert bad.all()
    with pytest.raises(ValueError):
        compare(pending,ref,np.arange(3),result,np.ones(3,np.int32))
