import pytest

from marker_readback import detail,summarize


def case(seed,complete,supported):
    r = dict(stage="dev",condition="c",case=f"x{seed}",seed=seed,taxa=8,minimum_cut=3 if supported else 2,
             status="complete" if complete else "no_eligible_markers",strict=int(complete),
             admissible=str(supported),rescue=str(supported and not complete))
    actual = {k:dict(topology_gate=True,split_recall=1.,clade_recall=.8,rf=0,rooted_rf=2)
              for k,t in (("strict",complete),("mask",supported)) if t}
    return r,actual


def test_denominators():
    a = [detail(*case(i,s,m)) for i,(s,m) in enumerate(((True,True),(False,True),(False,False),(True,False)))]
    all_cases, = (r for r in summarize(a) if r["stratum"]=="all")
    assert all_cases["paired"]==1 and all_cases["abstain"]==1 and all_cases["rescue"]==1
    assert all_cases["initial"]==.5 and all_cases["conditional"]==.75
    r,obs = case(5,False,True)
    with pytest.raises(ValueError,match="Missing"):
        detail(r,{})
    r["rescue"]="False"
    with pytest.raises(ValueError,match="gate"):
        detail(r,obs)
