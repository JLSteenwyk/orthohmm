import numpy as np
import pytest

from expansion_layers import partition,policy,pillars


def test_pillar_labels_are_nonempty_text():
    class Input:
        names = ["a","b","c"]
    result,counts = pillars(Input,np.array([0,0,3]),{"p":["a","b"],"q":["c"]},set(Input.names))
    assert result["tp"]==1 and result["f1"]==1
    assert counts.tolist()==[[1,0,0],[0,0,0]]


def fixture():
    # x/y overlap below an uncertain join with a different species z.
    return [dict(node_id=key,genes=key,event="leaf",parent_node_id=parent)
            for key,parent in zip("xyz",("v","v","u"))]+[
        dict(node_id="v",parent_node_id="u",event="duplication",pair_event="duplication",
             species_tree_node="S0000",genes="x,y",species_overlap_count="1"),
        dict(node_id="u",parent_node_id="",event="duplication",pair_event="uncertain",
             event_confidence="medium",mapping_conflict="true",
             species_tree_node="S0000",genes="x,y,z",species_overlap_count="0")]


def evaluate(nodes):
    return partition(nodes,{"x":0,"y":1,"z":2},[1,1,2])


def test_nested_overlap_splits_root_but_pair_event_is_local():
    nodes = fixture()
    groups,calls,outside = evaluate(nodes)
    assert sorted(groups)==[[0],[1],[2]]
    assert {frozenset(c) for c in calls}=={frozenset([0,2]),frozenset([1,2])}
    assert outside==2
    nodes[3]["species_tree_node"]="S0001"
    groups,calls,outside = evaluate(nodes)
    assert len(groups)==1 and outside==0 and len(calls)==2


@pytest.mark.parametrize("change",[
    {"event_confidence":"high"},{"pair_event":"duplication"},{"species_overlap_count":"3"},
    {"genes":"x,z"},{"species_tree_node":"S0001"},{"parent_node_id":"missing"}])
def test_inconsistent_record(change):
    nodes = fixture()
    nodes[-1].update(change)
    with pytest.raises(ValueError):
        evaluate(nodes)


def test_policy_does_not_rewrite_native_calls():
    old = np.array([0,1,1,2])
    new = np.arange(4)
    raw = np.array([1,2,6])
    stats = dict(families=2,trees=1,nested_uncertain=2)
    ctl = dict(candidate_families=2,reconciled_families=1,root_hogs=3,ortholog_pairs=3)
    unfiltered,matched = policy(False,old,old,raw,raw,stats,dict(results=ctl))
    assert matched.tolist()==[6] and unfiltered["outside_delivered_roots"]==2
    revised = dict(results=dict(ctl,root_hogs=4,ortholog_pairs=0),
                   membership_reconciliation=dict(ortholog_pairs_removed=3,root_hogs_added=1))
    filtered,other = policy(True,old,new,raw,raw[:0],stats,revised)
    assert filtered["removed_by_detachment"]==1 and other.tolist()==[6]
    with pytest.raises(ValueError):
        policy(True,old,new,raw,raw[-1:],stats,revised)
    with pytest.raises(ValueError):
        policy(False,old,old,raw,matched,stats,dict(results=ctl))
