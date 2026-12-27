from hashlib import sha256

import numpy as np
import pytest

from secondary_parity import compare, block


def test_signed_zero_matters():
    assert np.array_equal(np.array([0.]), np.array([-0.]))
    with pytest.raises(ValueError, match="bytes"):
        compare(np.array([0.]), np.array([-0.]), "norm")


@pytest.mark.parametrize("a,b", [(np.ones(2), np.ones(1)), (np.ones(2), np.ones(2,np.float32)),
                                (np.array([np.nan]), np.array([np.nan])), (-np.ones(3), -np.ones(3))])
def test_reject_invalid_arrays(a,b):
    with pytest.raises(ValueError):
        compare(a,b,"eval")


def test_check_block_reconstructs_query_and_target_indices(tmp_path):
    arrays = dict(pending=np.array([[1,-1],[11,2]],np.int32),raw=np.array([2,8,0],np.int32),
                  norm=np.array([.2,1.,0.]),eval=np.array([1e-4,0.,4.]))
    paths = [tmp_path/k for k in "ab"]
    for p in paths:
        p.mkdir()
        for k,v in arrays.items():
            np.save(p/f"block-3-{k}.npy",v,allow_pickle=False)
    row = dict(block=3, proposals=3, width=2, significant=1, max_raw=8,
               query=sha256(np.array([0,1,1],np.int32)).hexdigest(),
               target=sha256(np.array([1,11,2],np.int32)).hexdigest())
    for k,v in arrays.items():
        row[{"eval":"evalues","norm":"normalized"}.get(k,k)] = sha256(v).hexdigest()
    result = block(paths,row,1e-4)
    assert [result[k] for k in ("positive","rejected","equality","raw_zero")] == [1,2,1,1]
    with pytest.raises(ValueError,match="Population"):
        block(paths,dict(row,query=row["target"]),1e-4)
