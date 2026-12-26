import numpy as np
import pytest

from screen_envelope import repeat,rules


def test_reused_tree_is_not_replication():
    f = np.array([[1,1,1],[2,1,2],[0,3,2],[2,2,2]])
    ok = f>0
    ok[1,1] = False
    assert repeat(f,ok).tolist()==[False,False,True,False]
    with pytest.raises(ValueError):
        repeat(f,np.ones_like(ok))


def test_unstable_context_vetoes_consensus_without_dropping_local_votes():
    ok = np.ones((1,3),bool)
    s = np.ones((1,3,8),int)
    s[0,0,0] = 0
    z = dict(local=ok,tree=ok,keys=np.array([1]),votes=np.array([[1,2,2]]),
        global_ok=np.array([[0,1,1]],bool),margin=np.ones((1,2)),parent=np.ones(1,bool))
    roots = dict(keys=z["keys"],active=ok,support=s,denominator=np.ones((1,3,4),int))
    trial = dict(rules(np.arange(2),z,roots))
    assert not len(trial["source_ties_strict_consensus"])
    assert not len(trial["block_ties_strict_multiple"])
    assert trial["block_ties_strict_consensus"].tolist()==[1]
    assert trial["source_ties_overlap_multiple"].tolist()==[1]
