import pytest
from tie_scores import compare, summarize


def test_difference_is_not_a_net_count():
    a,b,c = {1,2},{2,3},{1,3}
    assert compare(c,a,b)==dict(original=2,switched=2,resolved=1,induced=1,remaining=2)
    assert compare(b,a,b)["remaining"]==0
    assert compare(a,b,b)["induced"]==2


def test_unrequested_boundary_change():
    x = dict(case="A",arm="recovery",mode="seq",trees=0,reps=3,exchangeable=2,old_roots="x",
             new_roots="x",old_queries="o",new_queries="n",switched_roots=0)
    data = {(k,c):({},dict(x,kind=k,switch=c),set()) for k in ("matched","genes") for c in ("sham","R")}
    assert len(summarize(data,["sham","R"])[1])==4
    data["genes","R"][1]["reps"]+=1
    with pytest.raises(ValueError):
        summarize(data,["sham","R"])
