import numpy as np
import pytest
from complete_transfer import verify,partition,counts


def test_independent_set_mismatch_even_at_equal_counts():
    truth = {(0,1),(1,2)}
    sp = np.array([1,2,1])
    a = partition(np.array([2,2,2]),sp)
    verify(a,truth,counts(truth,truth))
    with pytest.raises(ValueError,match="Independent pair mismatch"):
        verify(a,truth,counts({(0,1),(0,2)},truth))
