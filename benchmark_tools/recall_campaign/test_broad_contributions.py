from collections import Counter

import pytest

from broad_contributions import CHANNELS,contributions
from broad_precision import capacity


def test_signed_changes_with_seed_mixed_support():
    original = capacity(90,10,120,103,12)
    changes = dict(added_tp=15,added_fp=4,lost_tp=2,removed_fp=2)
    events = {k:Counter() for k in CHANNELS}
    events["hmm_island"].update(tp=9,fp=1,short_cross_fp=1)
    events["hmm_complement"].update(tp=5,fp=3,long_cross_fp=2,unrelated_fp=1)
    events["same_source"].update(tp=1)
    result = contributions(original,changes,events)
    assert result["all"]["net"]==pytest.approx(103/115-.9)
    assert result["hmm_island"]["net"]==0
    assert result["same_source"]["removed_fp"]==180/11500
    assert result["same_source"]["lost_tp"]==-20/11500
    assert result["hmm_complement"]["long_cross_fp"]==-180/11500
    events["hmm_island"]["short_cross_fp"]=2
    with pytest.raises(ValueError):
        contributions(original,changes,events)
    with pytest.raises(ValueError):
        contributions(original,dict(changes,added_tp=16),events)
