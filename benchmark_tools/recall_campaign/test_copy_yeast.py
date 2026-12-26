import pytest
from copy_yeast import check_priority


def test_w_is_retained_and_p_can_be_blocked():
    check_priority(set(),{1,2},{2,3,4},{1,2,3})
    for bad in ({1,3,4},{1,2,5}):
        with pytest.raises(ValueError):
            check_priority(set(),{1,2},{2,3,4},bad)
