"""Cross-window results cannot depend on arbitrary pairing."""
import pytest
from campaign_drift import contrast


def test_unpaired_contrast():
    a,b = [1.,2.,3.],[5.,7.,11.]
    result = contrast(a,b)
    assert contrast(a,b[::-1])==result and contrast(a[::-1],b)==result
    assert result["later_over_earlier"]==3.5 and result["separated"]
    assert not contrast(a,[2.,4.,6.])["separated"]
    with pytest.raises(ValueError):
        contrast(a,[2.,4.])
    with pytest.raises(ValueError):
        contrast(a,[1.,2.,float("nan")])
