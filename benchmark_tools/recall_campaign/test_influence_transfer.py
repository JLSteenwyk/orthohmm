import pytest

from influence_transfer import contrast


def test_anchored():
    z = contrast({1,2,3},{1,2,3,4,5,6},{1,3,4,7})
    assert z["added_tp"]==1 and z["added_fp"]==2
    assert z["d_fn"]==-1 and z["d_precision"]<0
    assert z["marginal"]==pytest.approx(1/3)
    with pytest.raises(ValueError):
        contrast({1,2},{1,3},{1,3})
