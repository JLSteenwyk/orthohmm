import numpy as np
import pytest

from lineage_joint import choose,tiers


def test_prespecified_nomination():
    rows = [dict(experiment=k,mean_F1=f,advance="True") for k,f in [("A",.8),("B",.81),("C",.81)]]
    results = [dict(experiment=k,tp=p,endpoint=i,dataset="s",extra_pairs=n,
                    vs_selected_delta_precision=0,vs_selected_delta_recall=0,vs_selected_delta_f1=0)
               for k,p,n in [("A",2,2),("B",3,5),("C",3,4)] for i in range(5)]
    assert choose(rows,results)=="C"
    results[-1]["vs_selected_delta_precision"]=-1.e-9
    assert choose(rows,results)=="B"
    with pytest.raises(ValueError):
        choose(rows,results[:-1])
    assert choose(rows[:1],results) is None


def test_disjoint_tiers():
    yes = np.ones(4,bool)
    first = np.array([True,False,True,False])
    z = dict(rbh=yes,strict=first,site=np.tile([0,0,0,70,0,0],(4,1)),prior=first,
             inside=yes,keys=np.arange(4),identity=np.arange(4.),raw=np.ones(4),
             centered=np.ones(4),rivals=yes,direct=yes,block_rbh=yes,block_direct=yes,
             members=np.ones(4),valid=yes,local=np.array([1.,2.,2.,1.]),votes=np.full(4,4))
    all_cases = list(tiers(z,z))
    assert len(all_cases)==58
    for tag,keys,n,new in all_cases:
        assert len(keys)==len(np.unique(keys))
        if tag!="L":
            assert n==1 and keys[0]==0
            if new:
                assert new==2 and set(keys[-2:])=={1,3}
