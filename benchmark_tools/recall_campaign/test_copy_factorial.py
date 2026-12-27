import numpy as np
import pytest

from copy_factorial import CELLS, contrasts


def test_paired_intervention_and_within_draw_interaction():
    cells = dict(zip(CELLS, map(np.array, ([2,7],[4,7],[5,5],[8,5]))))
    d = dict(contrasts(cells))
    np.testing.assert_equal(d["medium"],[2.5,0])
    np.testing.assert_equal(d["large"],[3.5,-2])
    np.testing.assert_equal(d["interaction"],[1,0])
    np.testing.assert_equal(d["medium"]+d["large"],d["neither"])
    del cells["neither"]
    assert set(dict(contrasts(cells))) == {"no_medium","no_large"}
    del cells["observed"]
    with pytest.raises(KeyError):
        list(contrasts(cells))
