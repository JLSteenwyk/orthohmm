from itertools import combinations
import pytest

from search_paths import linked, trace, closure, check_stage, membership, undirected


def test_each_path_class_including_within_species_and_late_calls():
    # 0 and 1 are from the same taxon. Its edges can still contribute paths.
    a = {(i,i+1) for i in range(5)}
    hits = a - {(4,5)}
    rivals = hits - {(3,4)}
    last = rivals - {(2,3)}
    taxa=[0,0,1,2,3,4,5]
    calls = {(0,i) for i in range(2,7)}
    v = list(trace((hits,a,calls),(rivals,last,set()),{(0,2)},len(taxa)))
    assert len(v)==5 and all(p["direct"]=="neither" for p in v)
    assert {p["path"]:(p["tp"],p["fp"],p["other_path"]) for p in v}=={
        "same_edges":(1,0,1), "shared_hits":(0,1,0), "arm_hits":(0,1,0),
        "other_edge":(0,1,0), "unconnected":(0,1,0)}
    assert closure(linked(last,7),taxa)=={(0,2),(1,2)}
    assert not closure(linked(set(),7),taxa)


def test_support_and_exclusion():
    own={(0,1),(0,2)}
    peer={(0,2),(0,3)}
    final=set(combinations(range(4),2))
    group=list(trace((own,set(),final),(peer,set(),{(1,3)}),final,4))
    assert {r["direct"]:r["tp"] for r in group}=={
        "both":1,"own_only":1,"other_only":1,"neither":2}
    assert not list(trace((own,set(),peer),(peer,set(),peer),final,4))


def test_edges_and_stage_rejection():
    assert undirected([1,1,2],[1,2,1],3)=={(1,2)}
    with pytest.raises(ValueError):
        undirected([0],[3],3)
    with pytest.raises(ValueError):
        undirected([0],[],2)
    with pytest.raises(ValueError):
        check_stage({(0,1)},{(0,1)},dict(tp=0,fn=1,fp=0))


def test_member_labels(tmp_path):
    s=tmp_path/"part"
    idx=dict(a=0,b=1,c=2)
    s.write_text("a b c\n")
    assert membership(s,idx,[0,1,0])=={(0,1),(1,2)}
    for bad in ("a c\n","a b\nb c\n","a b\n\nc\n"):
        s.write_text(bad)
        with pytest.raises(ValueError):
            membership(s,idx,[0,1,0])
