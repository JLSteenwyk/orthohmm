from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
import pytest

from partition_paths import codes, describe


def test_absent_unreported_and_ineligible():
    ref = SimpleNamespace(keys=np.array([1, 9, 15, 24, 3, 5, 9]), eligible=np.arange(7) != 4)
    tags = codes(np.array([3, 5, 9, 16]), np.array([1, 2, 255, 3], np.uint8), ref)
    assert tags.tolist() == [0, 255, 0, 0, 0, 2, 255]


def test_identical_relationship_in_two_scoring_units_is_not_pooled():
    ref = SimpleNamespace(fi=np.array([0, 1, 1, 1]), x=np.array([0, 0, 0, 1]),
                          y=np.array([1, 1, 3, 0]), positive=np.array([1, 1, 1, 0], bool),
                          name="SwissTrees")
    old, new, peer = (SimpleNamespace(pred=x, tp=x & ref.positive) for x in
                      np.array([[1,1,0,0], [0,0,0,1], [1,1,0,1]], bool))
    evidence = dict(vars(ref), final=old.pred)
    policy = dict(refined=np.array([5, 5, 0, 0]), candidates=np.array([5, 5, 2, 0]))
    native, donors = np.array([1, 1, 4, 2]), np.array([1, 1, 7, 0])

    def read():
        return list(describe(ref, evidence, (old, new, peer), policy, native, donors))

    with patch("partition_paths.original", return_value=[("transient_cluster", ref.positive & ~old.tp)]):
        result = read()
        assert [(r["unit"],r["reason"],r["donor"],r["n"]) for r in result] == [
            (0,"control_hit",1,1), (1,"control_hit",1,1), (1,"transient_cluster",7,1)]
        donors[-1] = 1
        with pytest.raises(ValueError, match="offer"):
            read()
        donors[-1] = 0
        native[-1] = 0
        with pytest.raises(ValueError, match="recovery"):
            read()
