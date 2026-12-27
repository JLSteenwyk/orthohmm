import math

import numpy as np
import pytest

from matched_calls import joined, matched, patterns
from matched_overlap import intersections, spectrum, totals, unpack
from reference import Reference
from scores import Outcome


def test_overlapping_groups_are_not_transitive_or_double_counted():
    r = Reference("OrthoBench",[("a",0,1,True,False),("b",2,3,True,False)],np.arange(5))
    r.groups = {0:{0,1},1:{2,3}}
    r.excluded = {0:{4},1:set()}
    r.selected = {0,1,2,3}
    result,profile = joined(r,[{0,1},{1,2},{1,2,4}])
    assert profile==dict(groups=3,overlap=2,assigned=4)
    assert result.summary["tp"]==result.summary["fn"]==1
    assert result.fp=={(0,1,2),(1,2,1),(1,2,4)}


def test_three_preserves_within_species_pairs_and_ignores_unlabelled_proteins():
    r = Reference("Three Kingdoms",[(0,0,1,True,False),(1,2,3,True,False)],np.zeros(5,int))
    r.owner = {0:0,1:0,2:1,3:1}
    r.selected = set(r.owner)
    after,stats = joined(r,[{0,1,2},{1,2,4}])
    assert after.fp=={(0,2),(1,2)}
    assert after.summary["tp"]==after.summary["fn"]==1
    assert stats["overlap"]==2
    assert np.array_equal(after.counts[:,1],[1,1])


def test_incidence_counts_include_only_observed_false_calls():
    ref = Reference("SwissTrees",[("a",0,1,True,False),("a",0,2,False,False),
                        ("b",1,3,True,False),("b",1,4,True,False)],np.arange(5))
    x = Outcome(ref,pairs=np.array([1,2]))
    y = Outcome(ref,pairs=np.array([1,8]))
    raw = list(patterns([x,y],x,y))
    data = unpack(raw)
    assert totals(data,["x","y"])==[("x",(1,1,2)),("y",(2,0,1))]
    a,b = intersections(data,["x","y"])
    assert a["both_tp"]==a["recovery_only_tp"]==a["other_only_fp"]==1
    assert b["gain_also_other_tp"]==b["both_missed"]==1
    summary = {(r["kind"],r["transition"]):r for r in spectrum(data)}
    assert summary["positive","uncalled"]["total"]==1
    assert summary["false_call","lost"]["n1"]==1
    for extra in ([raw[0]],[dict(raw[0],supporting=32)],[dict(raw[0],count=0)],
                  [dict(kind="false_call",control=0,recovery=0,other_mask=0,supporting=0,count=1)]):
        with pytest.raises(ValueError):
            unpack(raw+extra)


def test_reconstruction_tolerance_does_not_admit_changed_predictions():
    a = (.7,.7,.7)
    assert matched("reference",a,a)==0
    for x in [.7000001,math.nan,0,math.inf]:
        with pytest.raises(ValueError):
            matched("reference",(.7,x,.7),a)
