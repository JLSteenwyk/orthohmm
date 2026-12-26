import numpy as np

import track_decisions as model
from reference import Reference
from scores import Outcome


def test_opposing_outgroups_block_both_directions():
    counts = np.array([[[0,2,1],[0,1,0]], [[1,1,0],[1,0,0]], [[3,0,0],[0,0,0]],
                       [[1,1,1],[0,0,0]], [[2,0,0],[2,0,0]]])
    data = dict(keys=np.arange(1,6),boundaries=[0,2,4,5],counts=counts)
    policies = {k:(list(a),list(b)) for k,a,b in model.rules(data)}
    assert len(policies)==44
    assert policies["unique_1_both_full"]==([3,5],[1])
    assert policies["unique_2_free_partial"]==([5],[1])
    assert policies["strong_1_both_full"]==([5],[])


def test_oracle_credits_only_improving_pairs():
    ref = Reference("TreeFam-A",[(0,0,i,i%2==1,False) for i in range(1,5)],np.arange(5))
    prior = Outcome(ref,pairs=np.array([1,2]))
    actual,bound = model.score(ref,prior,np.array([3,4]),np.array([1,2]))
    assert actual.summary==prior.summary
    assert bound.summary["fp"]==0 and bound.summary["tp"]==2
    assert actual.change(prior)["lost_tp"]==1 and actual.change(prior)["added_fp"]==1
