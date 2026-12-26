import numpy as np
import pytest
from event_rate_errors import classify_routes


def test_disjoint_support_only():
    extra = np.array([2,4])
    data = classify_routes(extra,[2,7],[4,9],1)
    assert data["D"].tolist()==[4]
    for old in ([],[2,4]):
        with pytest.raises(ValueError):
            classify_routes(extra,old,[4,9],1)
