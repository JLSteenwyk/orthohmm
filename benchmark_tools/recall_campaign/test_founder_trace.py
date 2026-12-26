import pytest
from founder_trace import decode,explain


def test_trace_distinguishes_mixed_sources():
    origin = dict(a=(0,0,0,None),b=(0,1,1,7),c=(0,2,0,3),d=(0,3,0,3))
    source = dict(a=1,b=1,c=2,d=3)
    final = dict.fromkeys(origin,4)
    truth = {("a","c"),("c","d")}
    out = explain([set(),{("a","b"),("b","c"),("c","d")}],truth,
        source,final,{4:"join"},origin,[{"stem":.3}])
    assert out["added","same_source","0.3","different",True]["fp"]==1
    assert out["added","join","0.3","different",True]["fp"]==1
    assert out["added","join","0.3","same",False]["tp"]==1


def test_explain_checks_partitions_and_truth():
    with pytest.raises(ValueError):
        decode([{"genes":"g,g","source_family":1}],{"g":1})
    with pytest.raises(ValueError):
        explain([set(),{("a","b")}],set(),{"a":0,"b":1},{"a":2,"b":2},
                {2:"join"},dict(a=(0,0,0,None),b=(0,1,0,None)),[{}])
