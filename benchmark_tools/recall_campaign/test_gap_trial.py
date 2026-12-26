import pytest

from gap_trial import mask_eligibility


def test_gaps_and_minimum_retention():
    assert mask_eligibility(18,18,6)=="unchanged"
    assert mask_eligibility(50,19,11)=="short"
    assert mask_eligibility(50,20,10)=="use"
    assert mask_eligibility(50,20,9)=="low_coverage"
    with pytest.raises(ValueError):
        mask_eligibility(10,11,10)
