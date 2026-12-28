import numpy as np
import pytest

from median_search import verify


def batch(q, t, v):
    return np.array(q, np.int32), np.array(t, np.int32), np.array(v, np.float64)


def test_hit_comparison():
    n = 70000
    allowed = np.arange(n) >= 3
    hits = batch([3, 3, n-1], [2, 1, n-2], [5.0, 8.0, 7.0])
    expected = batch([n-1, 3], [n-2, 2], [7.0, 5.0])
    first = batch([0, 1, 3], [3, 3, 1], [6.0, 8.0, 8.0])
    assert verify(n, allowed, hits, first, expected)["common"] == 1
    first[-1][2] = np.nextafter(8., np.inf)
    with pytest.raises(ValueError, match="Repeated"):
        verify(n, allowed, hits, first, expected)
    first[-1][2] = 8.0
    expected[2][0] = np.nextafter(7., -np.inf)
    with pytest.raises(ValueError, match="boundary"):
        verify(n, allowed, hits, first, expected)
    with pytest.raises(ValueError, match="Duplicate"):
        verify(n, allowed, batch([3, 3], [2, 2], [5., 5.]), first, expected)


def test_empty():
    empty = batch([], [], [])
    calls = batch([1], [2], [3.])
    assert verify(4, np.zeros(4, bool), empty, calls, empty)["accepted"] == 0
    with pytest.raises(ValueError, match="boundary"):
        verify(4, np.ones(4, bool), empty, calls, calls)
