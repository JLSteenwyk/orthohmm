import numpy as np
import pytest

import ancestral_bridges as p
import bridge_read
from common import HERE, digest


def test_lock():
    assert digest(HERE/"ANCESTRAL_BRIDGES.md") == p.LOCK
    assert bridge_read.alg is p


def case():
    sp = np.array([0,0,1,2])
    ids = {k:i for i,k in enumerate("abcd")}
    a = p.Product(np.arange(4),np.array([0,0,1,2]),np.empty(0,np.int64))
    b = p.Product(np.zeros(4,int),np.zeros(4,int),np.array([2,3,6,7,11],np.int64))

    def row(node, parent, genes, event="leaf"):
        return dict(node_id=node, parent_node_id=parent, source_family="f", genes=",".join(genes),
                    pair_event=event, species_overlap_count="0",event_confidence="high",mapping_conflict="false")

    rows = [row("root","","abcd","speciation"), row("ab","abc","ab","duplication"),
            row("abc","root","abc","speciation"), row("a","ab","a"),row("b","ab","b"),
            row("c","abc","c"),row("d","root","d")]
    primary = (np.array([0,2,0,2,3,3]),np.array([2,1,3,3,2,0]),np.ones(6))
    return rows,ids,a,b,sp,primary


def test_nested_and_permuted():
    data = case()
    rows,_,a,b,sp,_ = data
    series = list(p.build(*data))
    assert len(series)==6 and [len(k) for _,k,_ in series]==[0,5,5,5,5,5]
    for label,k,stats in series:
        current = p.combine(a,b,k,sp)
        assert np.array_equal(current.pairs,k)
        assert stats["trees"]==1 and stats["new_events"]==2*(label=="block")
        if label!="protein":
            assert np.ptp(current.groups)==0
    reverse = list(p.build(list(reversed(rows)),*data[1:]))
    assert all(np.array_equal(x[1],y[1]) for x,y in zip(series,reverse,strict=True))


@pytest.mark.parametrize("hits,level",[
    ([2,6,8,9],0), ([2,9],1), ([2],2), ([],4)])
def test_support(hits,level):
    left,right,groups = np.array([0,1]),np.array([2]),np.array([0,0,1,2])
    assert p.support(left,right,groups,np.array(hits))==level
    if level==2:
        assert p.support(left,right,np.arange(4),np.array(hits))==3


def test_group_truncated_by_hog():
    rows,ids,a,b,sp,primary = case()
    b.groups[0] = 1
    b.pairs = np.array([6,7,11],np.int64)
    # Both copies are removed from the projection, even the uncut second copy.
    _,good = p.admitted(a,b)
    assert good.tolist()==[False,False,True,True]
    _,added,stats = list(p.build(rows,ids,a,b,sp,primary))[-1]
    assert added.tolist()==[11] and stats["kept_genes"]==2


def test_full_group_only():
    rows,ids,a,b,sp,primary = case()
    a.groups = np.array([0,1,2,2])
    _,added,stats = list(p.build(rows,ids,a,b,sp,primary))[-1]
    assert not added.size and stats["cuts_prior_group"]==2


def test_incomplete_event():
    rows,ids,a,b,sp,primary = case()
    b.pairs = b.pairs[1:]
    _,added,stats = list(p.build(rows,ids,a,b,sp,primary))[-1]
    assert added.tolist()==[3,7,11] and stats["not_delivered"]==1


def test_uncertain():
    data=case()
    data[0][0].update(pair_event="uncertain",mapping_conflict="true",event_confidence="medium")
    assert [len(x[1]) for x in p.build(*data)]==[0,2,2,2,2,5]


def test_unchanged_and_bypassed():
    rows,ids,a,b,sp,primary = case()
    a.candidate=b.candidate.copy()
    assert not list(p.build(rows,ids,a,b,sp,primary))[-1][1].size
    a.candidate=np.arange(4)
    assert not list(p.build([],ids,a,b,np.arange(4),primary))[-1][1].size
    with pytest.raises(ValueError,match="inventory"):
        list(p.build([],ids,a,b,sp,primary))


@pytest.mark.parametrize("defect",["leaf","parent","node","event","mapping","tree","hit"])
def test_rejection(defect):
    rows,ids,a,b,sp,h = case()
    if defect=="leaf":
        rows[3]["node_id"] = "d"
    if defect=="parent":
        rows[3]["parent_node_id"] = "missing"
    if defect=="node":
        rows.append(rows[-1])
    if defect=="event":
        rows[0]["genes"] = "b,c,d"
    if defect=="mapping":
        rows[0]["mapping_conflict"] = "true"
    if defect=="tree":
        b.candidate[0]=3
    if defect=="hit":
        h[0][1]=100
    with pytest.raises(ValueError):
        list(p.build(rows,ids,a,b,sp,h))


def test_keep_previous():
    _,_,a,b,sp,_=case()
    a.groups=np.array([0,0,0,2])
    a.pairs=np.array([2,6],np.int64)
    new=p.combine(a,b,np.array([3,7,11]),sp)
    assert np.array_equal(new.pairs,b.pairs)
    with pytest.raises(ValueError, match="graft"):
        p.combine(a,b,np.array([2]),sp)

def test_runtime_identity(monkeypatch):
    calls = []
    monkeypatch.setattr(bridge_read.response.runner,"setup",lambda:calls.append(1))
    monkeypatch.setattr(bridge_read,"digest",lambda k: k.name)
    monkeypatch.setattr(bridge_read,"PIN",dict(panel_sha256="freeze.json",transfer_sha256="transfer.json"))
    assert bridge_read.validate_build()["recovery"]=="R138_frozen.json"
    assert calls==[1]
    monkeypatch.setitem(bridge_read.PIN,"transfer_sha256","changed")
    with pytest.raises(ValueError,match="freeze"):
        bridge_read.validate_build()
