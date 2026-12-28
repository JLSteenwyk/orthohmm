"""Statistical reader tests, including the full historical resampling convention."""
import numpy as np
import pytest

from benchmark_tools.score_ygob_groups import paired_bootstrap
from test_yeast_masks import fixture
import yeast_masks
import yeast_summary as y


def stringify(rows):
    return [{k:"NA" if v is None else str(v) for k,v in r.items()} for r in rows]


def test_replay_uses_the_same_paired_pillars_and_micro_estimates():
    panels = {
        "control":[(6,2,1.),(4,0,2.5),(5,7,1.),(3,3,0.)],
        "recovery":[(6,12,4.),(4,2,1.5),(5,6,1.),(3,3,0.)],
    }
    scores = {}
    for k,values in panels.items():
        scores[k] = dict(records=[dict(genes=n,pillar=str(i),tp=t,fp=f,fn=n*(n-1)//2-t)
                                  for i,(n,t,f) in enumerate(values)])
    earlier = paired_bootstrap(scores,"control",replicates=200,seed=61125)
    cols = []
    for x,z in zip(*panels.values(),strict=True):
        n,t,f = x
        cols.append([n*(n-1)//2]+[t,f,z[1],z[2],t,f]*2)
    data = np.array(cols)
    boot = y.draw(data,n=200)
    results = list(y.contrasts("drop_gene",data,y.axes(data.sum(axis=0)),boot))
    for r in results:
        ref = earlier["comparisons"]["recovery"][r["metric"]]
        assert 100*r["delta"]==pytest.approx(ref["difference_percentage_points"])
        assert [100*r["low"],100*r["high"]]==pytest.approx(ref["paired_95_percent_ci"])


def test_preserve_half_errors_on_unaffected_pillars():
    patterns,raw = yeast_masks.sufficient(*fixture())
    scores,changes = yeast_masks.summarize(patterns,raw)
    panels = y.unpack(stringify(patterns),stringify(raw))
    assert [len(panels[k]) for k in y.SCOPES]==[3,3,2,1,2]
    index = y.keyed(stringify(scores),"scope","mode","arm")
    transitions = y.keyed(stringify(changes),"scope","mode")
    for scope in y.SCOPES[1:]:
        inputs = {scope:{"screen_negative":(2,4,2),"screen_positive":(1,3,3),
                         "drop_pillar":(2,4,2),"drop_gene":None}[scope],"matched_genes":83385}
        data,rates = y.check_panel(panels[scope],scope,index,transitions,inputs)
        assert rates.shape==(6,3) and data.shape[1]==13
        transitions[scope,"phy"]["added_fp"] = "90"
        with pytest.raises(ValueError):
            y.check_panel(panels[scope],scope,index,transitions,inputs)
    broken = stringify(raw)
    broken[-1]["drop_pillar"] = broken[-1]["full"]
    with pytest.raises(ValueError):
        y.unpack(stringify(patterns),broken)


def test_reject_unassessed_ratios_and_missing_transitions():
    with pytest.raises(ValueError):
        y.axes(np.array([2,0,0]))
    with pytest.raises(ValueError):
        y.axes(np.array([0,0,5]))
    y.equal("NA",None)
    with pytest.raises(ValueError):
        y.equal("0",None)
    with pytest.raises(ValueError):
        y.equal("nan",0)


def test_disappearance_of_an_entire_pillar():
    raw,genes,labels,_,positive = fixture()
    profiles,units = yeast_masks.sufficient(raw,genes,labels,set("efg"),positive)
    groups = y.unpack(stringify(profiles),stringify(units))
    assert groups["drop_gene"]==groups["drop_pillar"] and len(groups["drop_gene"])==2
