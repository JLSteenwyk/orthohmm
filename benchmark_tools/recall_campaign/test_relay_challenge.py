import numpy as np
import pytest
import relay_challenge as rc


def test_independent_additions_and_overlap():
    sp = np.arange(5)
    base = np.array([0,0,1,2,3])
    target = {(0,1),(0,2),(1,2),(2,3)}
    score = rc.tr.histories.counts({(0,1)},target)
    cheap = np.array([0,0,0,1,1])
    guard = np.array([0,0,0,0,1])
    result,tp,fp = rc.evaluate(base,cheap,guard,sp,target,score)
    assert (tp,fp)==(2,0)
    assert result["guard"]["added_tp"]==3
    assert result["guard"]["added_fp"]==2
    with pytest.raises(ValueError):
        rc.evaluate(base,cheap,sp,sp,target,score)
