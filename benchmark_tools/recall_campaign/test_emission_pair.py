from types import SimpleNamespace as NS

import numpy as np
import pytest

from emission_pair import trial,proposed,fingerprints,compare


@pytest.mark.parametrize("gap_open,gap_extend",[(-12,-3),(-11,-2),(-5,0)])
def test_batch(gap_open,gap_extend):
    source = np.arange(256,dtype=np.uint8)
    q = NS(flat_sequences=source,offsets=np.array([0,128]),lengths=np.array([128,128],np.int32),
           num_sequences=2)
    matrix = trial.layout.engine.get_matrix("BLOSUM62")
    model = trial.layout.engine.build_profiles_batch
    assert fingerprints(proposed(q,matrix,None,gap_open,gap_extend))==fingerprints(model(q,matrix,None,gap_open,gap_extend))
    ref = fingerprints(model(q,matrix,None))[0][-1]
    rows = list(compare(q,matrix,None,ref,7,model,proposed))
    assert len(rows)==12
    for method in ("stock","sentinel"):
        assert sum(r["slot"] for r in rows if r["method"]==method)==3
    with pytest.raises(ValueError,match="full profile"):
        list(compare(q,matrix,None,"",7,model,proposed))
