import numpy as np
import pytest

from secondary_boundaries import Boundaries,repeat


def test_check_first_change(tmp_path):
    check = Boundaries(tmp_path,1e-4)
    check.vectors = dict(full=np.arange(6,dtype=np.uint8),classes=np.ones(6,np.uint8))
    check.fingerprint = repeat.sums(check.vectors)
    good = check.bracket(lambda x:x-1,"phase")
    assert good(42)==41
    assert [r["phase"] for r in check.observations]==["before_phase","after_phase"]
    check.vectors["classes"][1] = 0
    with pytest.raises(ValueError,match="representation"):
        check.compare("next")
    assert check.observations[-1]["affected"]=="classes"
    assert np.array_equal(check.vectors["classes"],np.load(tmp_path/"classes.npy"))
