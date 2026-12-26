import numpy as np
import pytest
from confirmation_summary import bootstrap


def test_all_shared_seed_conditions_remain_together():
    old = np.array([[[.25], [.50]], [[.75], [1.]]])
    chosen = old+np.array([[[.1], [-.1]], [[.2], [-.2]]])
    result = bootstrap(old,chosen)
    assert abs(result["low"][0]) < 1e-12 and abs(result["high"][0]) < 1e-12
    with pytest.raises(ValueError, match="complete"):
        bootstrap(old,chosen[:1])


def test_leave_one_out_extremes_are_seed_means():
    chosen = np.array([[[.3], [.5]], [[.4], [.6]], [[.5], [.9]]])
    result = bootstrap(np.zeros_like(chosen),chosen)
    assert result["deletion_low"][0] == pytest.approx(.45)
    assert result["deletion_high"][0] == pytest.approx(.60)
