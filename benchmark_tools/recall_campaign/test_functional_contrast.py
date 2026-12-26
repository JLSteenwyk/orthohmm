import numpy as np
import pytest

from functional_contrast import contrast


def test_retained_need_not_be_sampled_both_times():
    a = np.array([2, 5, 7])
    b = np.array([2, 5, 10])
    raw = (a, np.array([.6, .4, .5]))
    other = (np.array([2, 10]), np.array([.6, .1]))
    evidence = dict(score=.5, raw_sha256="stamp")
    row = contrast({}, a, b, "FAS", evidence, raw, other)
    assert row["retained_scored"] == 2
    assert row["both_scored"] == 1
    assert row["unique_scored"] == 1
    assert row["shared_mean"] == .6 and row["retained_mean"] == .5
    with pytest.raises(ValueError):
        contrast({}, a[:2], b, "FAS", evidence, raw, other)
