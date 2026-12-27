from itertools import combinations
from types import SimpleNamespace

import numpy as np
import pytest

import taxon_labels as lab
import taxon_sensitivity as s
from reference import Reference
from scores import Outcome, flatten


def panel(ep):
    taxa = {0,1,2,3}
    sp = np.repeat(sorted(taxa),3)
    positives = [("X", a, b, True, False) for a,b in combinations(range(0,12,3),2)]
    positives += [("X", 0,1,True,False), ("Y", 9,10,True,False)]
    negatives = [("X",3,7,False,False),("Y",3,7,False,False)]
    ref = Reference(ep, positives+negatives, sp)
    ref.groups = {0:range(5),1:range(2)}
    ref.owner = {3:0,7:1}
    hits = np.arange(len(positives+negatives))!=0
    errors = {8,9} if ref.macro else ({(0,3,7),(1,3,7)} if ep=="OrthoBench" else {(3,7)})
    o = Outcome(ref,pred=hits,fp=errors)
    return taxa, ref, list(lab.grid(ref,dict.fromkeys(s.ARMS,o))), o


@pytest.mark.parametrize("ep",s.ENDPOINTS)
def test_direct_filter(ep):
    taxa, ref, rows, o = panel(ep)
    model, spread = s.incidence(ep,taxa,1 if ep in ("VGNC","Three Kingdoms") else 2,rows)
    observed = list(s.deleted(taxa,spread))
    assert len(observed)==11
    for drop, counts in observed:
        keep = ~np.isin(ref.sp[ref.x],drop) & ~np.isin(ref.sp[ref.y],drop)
        fp = set() if set(drop)&{1,2} else o.fp
        expected = o.components(keep&o.tp,fp,keep&ref.positive&~o.tp)
        n, scores = s.measures(model,counts)
        assert n==int((keep&ref.positive).sum())
        assert set(scores.values())=={flatten(ref,expected)}


@pytest.mark.parametrize("field,value",[("x",-1),("y",4),("unit",2),("divisor",0),("positive",-1),
                                         ("s1_tp",1000),("p0_fp",-1)])
def test_failures(field,value):
    taxa,ref,rows,_ = panel("OrthoBench")
    rows[0][field]=value
    with pytest.raises(ValueError):
        s.incidence(ref.name,taxa,2,rows)


def test_change_detection():
    taxa,ref,rows,o = panel("VGNC")
    with pytest.raises(ValueError, match="stratum"):
        s.incidence(ref.name,taxa,1,rows+rows)
    with pytest.raises(ValueError, match="universe"):
        list(lab.grid(ref,{"of":o}))
    ref.x[0] = -1
    with pytest.raises(ValueError, match="Unmapped"):
        list(lab.grid(ref,dict.fromkeys(s.ARMS,o)))


def test_empty():
    with pytest.raises(ValueError, match="Empty"):
        s.measures(SimpleNamespace(macro=False),np.zeros((1,5,3),int))


def test_signs():
    estimates = dict.fromkeys(s.ARMS, (0.8,0.7,0.75))
    other = dict(estimates,p1=(0.799,0.705,0.751))
    lower = dict(estimates,p1=(0.799,0.699,0.749))
    data = [("0",1,4,estimates), ("0+1",2,2,other), ("0+2",2,3,lower), ("1+2",2,5,estimates)]
    row, = (r for r in s.summary("VGNC",data)
            if (r["omitted"],r["comparison"],r["metric"])==(2,"phy","precision"))
    assert [row[k] for k in ("lower","ties","both_p_f1_lower","argmin","argmax")]==[2,1,1,"0+1;0+2","1+2"]
