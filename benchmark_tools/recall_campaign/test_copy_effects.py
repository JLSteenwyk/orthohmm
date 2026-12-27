import numpy as np
import pytest

from copy_effects import balanced, contrasts


def test_recovered_and_removed_are_both_needed():
    row = dict(gained=6, lost=3, retained=8, before=11, after=14)
    assert balanced(row, "11", "14") == (6, 3, 8)
    with pytest.raises(ValueError, match="transitions"):
        balanced(dict(row, retained=9), 11, 14)


def test_interaction_uses_each_paired_control_and_preserves_abstentions():
    cells = {("control","observed"): np.array([1,1]),
             ("control","no_large"): np.array([3,0]),
             ("recovery","observed"): np.array([5,7]),
             ("recovery","no_large"): np.array([8,np.nan])}
    records = list(contrasts(cells))
    assert len(records) == 7
    np.testing.assert_equal(records[-1][2], np.array([1,np.nan]))
