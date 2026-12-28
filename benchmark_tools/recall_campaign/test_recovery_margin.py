from fractions import Fraction
from itertools import product

import numpy as np
import pytest

import margin_certificate as m
import recovery_margin as r


def unit(index=0,n=10,w=1,tp=3,add=3,lost=1,fp=2):
    return dict(index=index,positives=n,weight=w,retained_tp=tp,added_tp=add,
                lost_tp=lost,retained_fp=fp,added_fp=0,removed_fp=0)


def test_equality_is_not_loss():
    data = r.counts("VGNC",[unit()])
    for most in (True,False):
        result = r.margin(*data,1,most)
        assert result["last_safe_n"]==2
        assert result["first_loss_n"]==3
        assert result["control"]==result["last_rate"]==.4


@pytest.mark.parametrize("endpoint",["VGNC","Three Kingdoms","TreeFam-A","SwissTrees"])
def test_possible_exhaustion_and_equal_start(endpoint):
    data = r.counts(endpoint,[unit(tp=2,add=3,lost=0,fp=0)])
    x = r.margin(*data,1,True)
    assert x["last_safe_n"]==3 and x["control"]==x["last_rate"]
    assert x["first_loss_n"]==x["first_rate"]==x["first_f1"]=="NA"
    if not data[0].macro:
        y = r.margin(*data,0,True)
        assert y["control"]==y["recovery"]==1
        assert y["last_safe_n"]==0 and y["first_loss_n"]==1


@pytest.mark.parametrize("ep",["SwissTrees","OrthoBench"])
@pytest.mark.parametrize("axis,most",list(product([0,1],[False,True])))
def test_placement_matches_all_small_assignments(ep,axis,most):
    weights = [1/4,1/3] if ep=="OrthoBench" else [1,1]
    inp = r.counts(ep,[unit(w=weights[0]),unit(1,6,weights[1],2,2,1,1)])
    ref,before,after,capacity = inp
    scores = {}
    for a,b in product(range(4),range(3)):
        trial = after+np.array([[-a,a,a],[-b,b,b]])
        scores.setdefault(a+b,[]).append(r.flatten(ref,trial)[axis])
    limit = r.flatten(ref,before)[axis]
    last = max(k for k,v in scores.items() if (min if most else max)(v)>=limit)
    q = r.margin(*inp,axis,most)
    assert q["last_safe_n"]==last
    assert q["last_rate"]==(min if most else max)(scores[last])
    assert q["one"]==(min if most else max)(scores[1])


def test_extreme_position_ties_and_capacity():
    cost = [Fraction(1,3),Fraction(1,3),Fraction(1,2)]
    assert m.extreme(cost,[1,2,3],4,1)==[1,0,3]
    assert m.extreme(cost,[1,2,3],2,-1)==[1,1,0]
    assert m.extreme(cost,[1,2,3],0,1)==[0,0,0]
    with pytest.raises(ValueError,match="Capacity"):
        m.extreme(cost,[1,2,3],7,1)


@pytest.mark.parametrize("item",[unit(add=10),unit(tp=-1),unit(index=1),unit(w=.2)])
def test_invalid_scored_units(item):
    with pytest.raises(ValueError):
        r.counts("OrthoBench",[dict(item,weight=.25 if item["weight"]==1 else item["weight"])])


def test_certificate_rejects_a_wrong_first_loss():
    data = list(r.results())
    assert len(m.certify(data))==40
    changed = next(q for q in data if q["first_loss_n"]!="NA")
    changed["first_loss_n"]+=1
    with pytest.raises(ValueError,match="Crossing"):
        m.certify(data)
