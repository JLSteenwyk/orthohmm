import numpy as np
import pytest
from calibration_real import join


def test_join_batches_with_source_order_independence():
    a = {"keys":np.array([2,7]),"features":np.array([[1],[3]])}
    b = {"keys":np.array([4]),"features":np.array([[2]])}
    k,x = join([b,a])
    assert k.tolist()==[2,4,7] and x.ravel().tolist()==[1,2,3]
    with pytest.raises(ValueError):
        join([a,a])
