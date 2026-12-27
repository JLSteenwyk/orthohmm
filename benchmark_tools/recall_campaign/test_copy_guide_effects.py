from types import SimpleNamespace

import numpy as np
import pytest

import copy_guide_effects as e
import copy_guide_scores as r


def test_interaction_averages_both_orders():
    a,b,c,d = map(float,(3,6,8,13))
    t = e.terms(dict(AA=a,BA=b,AB=c,BB=d))
    assert t==dict(family_A=3,family_B=5,guide_A=5,guide_B=7,total=10,
                   guide=6,family=4,interaction=2)
    paired = e.terms({k:np.array([v,0,-v]) for k,v in zip(e.CELLS,(a,b,c,d))})
    for k,val in paired.items():
        np.testing.assert_array_equal(val,[t[k],0,-t[k]])


def test_no_guide_effect_with_distinct_families():
    t = e.terms(dict(AA=0.7,AB=0.7,BA=0.85,BB=0.85))
    assert t["family"]==t["total"]
    assert t["guide"]==t["interaction"]==0


def test_coverage_preserves_unannotated_and_deduplicates_keys():
    d = SimpleNamespace(n=10)
    ref = SimpleNamespace(name="SwissTrees",keys=np.array([11,11,13,15]))
    z = SimpleNamespace(tp=np.array([True,True,False,False]),fp={2})
    assert r.coverage(d,ref,z,6)==dict(positive_keys=1,negative_keys=1,unlabelled=4)
    with pytest.raises(ValueError,match="Contradictory"):
        r.coverage(d,ref,z,1)
    ref.name = "VGNC"
    z.fp = {(1,1)}
    with pytest.raises(ValueError,match="Contradictory"):
        r.coverage(d,ref,z,10)
    assert r.moves(np.array([1,3,5]),np.array([1,2,3,4]))==dict(common=2,new=2,removed=1)


def test_identical_file_uses_exact_same_calls():
    x = dict(guide="A",sha="run",pairs_sha="data")
    calls = np.array([4,6])
    y,rec,sha,same = r.exchange(None,(x,None,calls),(x,None,None))
    assert same and y is calls and rec=="run" and sha=="data"


def fixture():
    x,units = {},[]
    for j,m in enumerate(e.STRATA):
        for k in e.CELLS:
            good = (j+1)*int(k[0]=="B")+3
            bad = int(k[1]=="B")+1
            units.extend(dict(medium=m,cell=k,unit=str(i),tp=good,fp=bad,fn=10-good) for i in range(18))
            p,r_ = round((good+2)/(good+bad+4),8),round((good+2)/14,8)
            for end in e.ENDPOINTS:
                x[m,k,end] = dict(tp=18*good,fp=18*bad,fn=18*(10-good),precision=p,recall=r_,f1=2*p*r_/(p+r_))
    return x,units


def test_reuse_draws_across_medium_contrasts():
    x,units = fixture()
    result = list(e.effects(x,units,n=100))
    assert len(result)==3*4*8*3
    selected = [i for i in result if i["metric"]=="recall" and i["contrast"]=="total"
                and i["endpoint"]=="SwissTrees"]
    for row,v in zip(selected,(1.,2.,1.5,1.),strict=True):
        assert row["delta"]==pytest.approx(v/14)
        assert row["low"]==pytest.approx(v/14)
        assert row["high"]==pytest.approx(v/14)
    assert all(("low" in item)==(item["endpoint"]=="SwissTrees") for item in result)


@pytest.mark.parametrize("corruption",["drop","duplicate","truth","tp","score"])
def test_count_or_score_errors_stop_readback(corruption):
    x,units = fixture()
    if corruption=="drop":
        units.pop()
    if corruption=="duplicate":
        units.append(units[0])
    if corruption=="truth":
        units[2]["fn"]+=1
    if corruption=="tp":
        units[-2]["tp"]-=1
        units[-2]["fn"]+=1
    if corruption=="score":
        x["active","BA","SwissTrees"]["f1"]+=1e-4
    with pytest.raises(ValueError):
        list(e.effects(x,units,n=50))


def test_inventory_linkage_and_call_balance():
    x,changes,audit,homes,source = {},{},{},{},{}
    for m,(a,b) in e.STRATA.items():
        for p in (a,b):
            homes[p,] = dict(sha=p,guide=p,input_sha=p,trees="3",pairs_sha=p,delivered_pairs="9")
        for k in e.CELLS:
            h,g = (a if c=="A" else b for c in k)
            audit[m,k] = dict(policy=h,guide_source=g,guide=g,input_sha=h,trees="3",pairs="9",
                              receipt=h,pairs_sha=h,identity=str(h==g))
            for end in e.ENDPOINTS:
                obs = dict(tp=1,fp=1,fn=1,precision=.5,recall=.5,f1=.5,
                           positive_keys=1,negative_keys=1,unlabelled=7)
                source[h,end] = x[m,k,end] = obs
        for end in e.ENDPOINTS:
            for term in e.MOVES:
                changes[m,end,term] = dict(retained_tp=1,retained_fp=1,added_tp=0,added_fp=0,
                   lost_tp=0,removed_fp=0,marginal_precision="NA",delta_precision=0,delta_recall=0,
                   delta_f1=0,common=8,new=1,removed=1)
    e.verify_cells(x,changes,audit,homes,source)
    audit["active","BA"]["guide"]="no_large"
    with pytest.raises(ValueError,match="anchor"):
        e.verify_cells(x,changes,audit,homes,source)
    audit["active","BA"]["guide"]="observed"
    changes["inactive","SwissTrees","total"]["common"]=7
    with pytest.raises(ValueError,match="inventory"):
        e.verify_cells(x,changes,audit,homes,source)
    changes["inactive","SwissTrees","total"]["common"]=8
    x["active","AA","VGNC"]["unlabelled"]=8
    with pytest.raises(ValueError,match="coverage"):
        e.verify_cells(x,changes,audit,homes,source)
