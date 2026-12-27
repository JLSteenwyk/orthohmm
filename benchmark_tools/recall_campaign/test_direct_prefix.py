import numpy as np
import pytest
import direct_prefix as p


def test_opposing_labels_do_not_split_ties():
    d = dict(score=np.array([.9,.9,.8,0]),truth=np.array([1,0,1,1],bool),unit=np.zeros(4,int))
    base = [(1,0,5,1)]
    result = p.profile("VGNC",d,base)
    assert result["end"].tolist()==[0,2,3]
    assert result["eligible"].tolist()==[True,False,False]
    assert p.choose(result["f1"],result["eligible"])==dict(open=2,guarded=0)
    with pytest.raises(ValueError):
        p.recount("VGNC",d,base,result,0,.9)


def test_empty_and_invalid():
    assert p.blocks(np.zeros(10))[1].tolist()==[0]
    for v in (np.inf,np.nan,-1):
        with pytest.raises(ValueError):
            p.blocks(np.array([0,v,1]))


@pytest.mark.parametrize("ep",("OrthoBench","SwissTrees"))
def test_prefixes_against_independent_counts(ep):
    rng = np.random.default_rng(45)
    for _ in range(4):
        truth = rng.integers(0,2,size=57).astype(bool)
        d = dict(score=rng.integers(0,10,size=57),unit=rng.integers(0,4,size=57),truth=truth)
        # LCM far beyond signed int64.
        base = [(3,1,58,t if ep=="OrthoBench" else 1) for t in (1000003,1000033,1000037,1000039)]
        result = p.profile(ep,d,base)
        for i,cut in enumerate(result["cut"]):
            p.recount(ep,d,base,result,i,cut)


def test_common_cutoff_applies_all_tied_endpoints():
    def view(good):
        d = dict(score=np.array([.3]),truth=np.array([good]),unit=np.zeros(1,int))
        return p.profile("VGNC",d,[(10,1,5,1)])
    rows = list(p.selections(dict(a=view(True),b=view(False))))
    assert [(ep,i) for ep,s,k,i,*_ in rows if s=="common" and k=="guarded"]==[("a",0),("b",0)]
    assert [(ep,i) for ep,s,k,i,*_ in rows if s=="local" and k=="guarded"]==[("a",1),("b",0)]


def test_precision_can_recover_after_a_bad_prefix():
    d = dict(score=np.array([3,2,2]),truth=np.array([0,1,1],bool),unit=np.zeros(3,int))
    result = p.profile("Three Kingdoms",d,[(2,1,4,1)])
    assert result["eligible"].tolist()==[True,False,True]
    assert p.choose(result["f1"],result["eligible"])["guarded"]==2
