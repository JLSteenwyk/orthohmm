import pytest
from gap_character_joint import choose,identical_report


def test_only_allow_union_of_fields_na_padding():
    a=dict(tp="10",fn="0")
    b=dict(a,tn="NA")
    assert identical_report([a],[b])
    assert not identical_report([b],[a])
    assert not identical_report([a],[dict(b,tn="0")])
    assert not identical_report([a],[dict(b,tp="11")])
    assert not identical_report([a],[b,b])


def test_only_supported_and_complete_gains():
    data=[]
    summary=[]
    for name,n,v,change in (("a:none",1,.8,.2),("b:majority",1,.9,.1),("c:shared",3,.6,.1),
                        ("d:shared",2,.6,.1),("e:shared",2,.8,-.1),("f:bilateral",3,.5,.1)):
        data.append(dict(experiment=name,endpoint="x",dataset="d",extra_pairs=n,
                     vs_selected_delta_f1=.1,vs_selected_delta_precision=.1,vs_selected_delta_recall=change))
        summary.append(dict(experiment=name,point_gate="True",mean_F1=v,d_mean=.1))
    assert choose(summary,data,["x"])[0]=="d:shared"
    with pytest.raises(ValueError):
        choose(summary,data,["x","y"])
    with pytest.raises(ValueError):
        choose(summary,data+data,["x"])
