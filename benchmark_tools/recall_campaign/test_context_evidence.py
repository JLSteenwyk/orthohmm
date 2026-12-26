import numpy as np
import pytest

from context_evidence import merge, source_state


def test_complete_sources_can_still_lose_internal_pair_decisions():
    groups = np.repeat(np.arange(4), 2)
    prior = np.array([1, 19, 37, 55])
    ctx = dict(block=np.zeros(8, int), intact=np.ones(8, bool), regime=np.array([2]))
    roots = np.array([0,0,0,0,0,5,0,0])
    keys = np.array([1,2,4,6,19,55])
    tags = np.array([15,3,1,3,2,3], np.uint8)
    state = source_state(groups,prior,ctx,roots,keys,tags)
    assert state["intact"].tolist() == [True]*4+[False]*2+[True]*2
    assert state["protected"].tolist() == [True]*2+[False]*4+[True]*2
    assert state["keys"].tolist() == [2,6]
    assert state["retained"].tolist() == [1,0,0,1]
    with pytest.raises(ValueError):
        source_state(groups,prior,ctx,roots,keys,tags|16)
    tags[0] = 6  # High flag for a resolution with no prediction.
    with pytest.raises(ValueError):
        source_state(groups,prior,ctx,roots,keys,tags)
    tags[0] = 15
    with pytest.raises(ValueError):
        source_state(groups,prior,ctx,roots,np.array([1,2,5,6,19,55]),tags)


def test_merge_proposals_cannot_drop_duplicates():
    x, f = merge([[8,6],[7]],[[2,4],[3]])
    assert x.tolist() == [6,7,8]
    assert f.tolist() == [4,3,2]
    with pytest.raises(ValueError):
        merge([[1],[1]],[[2],[2]])
