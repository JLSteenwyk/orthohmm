import random
import numpy as np
import pytest
from context_replication import audit,gate,lg_gamma,CONDITIONS,SEEDS,panel,release,REVIEW,REVIEW_SHA


@pytest.mark.skipif(not (REVIEW/"verified.json").exists(),reason="requires R386 record")
def test_reviewed_conditional_replication():
    assert release()["review"]==REVIEW_SHA


def test_replica_disjoint_without_exposing_history():
    old = set().union(*panel.SEEDS.values())
    new = set().union(*SEEDS.values())
    assert not old&new and len(new)==12
    t = panel.tree(4,random.Random(1912))
    np.random.seed(9)
    s = np.random.get_state()
    a = lg_gamma(t,74,.7,8100112133)
    assert np.random.get_state()[2]==s[2]
    np.random.seed(89)
    assert a==lg_gamma(t,74,.7,8100112133)
    assert a!=lg_gamma(t,74,.7,8100112134)


def test_activity_not_complete_is_not_enough():
    trials = [dict(taxa=4,seed=i,status="complete",active=i==0,condition=c,d_fragments=0)
              for i in range(6) for c in CONDITIONS]
    strata = [dict(taxa=4,condition=c,block="all",metric=m,mean=0,endpoint=e)
              for c in CONDITIONS for e in ("native","ancestral") for m in audit.MEASURES]
    assert not next(gate(trials,strata,{4:range(6)},True))["eligible"]
    trials[-1]["active"] = True
    assert next(gate(trials,strata,{4:range(6)},True))["eligible"]
    strata[0]["mean"] = -.000001
    assert not next(gate(trials,strata,{4:range(6)},True))["eligible"]
    with pytest.raises(ValueError):
        next(gate(trials[1:],strata,{4:range(6)},True))
