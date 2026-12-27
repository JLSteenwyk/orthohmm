import numpy as np
import pytest

from second_flows import (NEGATIVE, POSITIVE, Opportunities, aggregate, availability,
                          directed, export)


def test_no_error_rows_is_not_missing_evidence(tmp_path):
    export(tmp_path,"errors",[])
    assert (tmp_path/"errors.tsv").read_text().splitlines() == [
        "mode\tendpoint\tprimary\tstage\tremoved_fp\tadded_fp\tretained_fp"]
    with pytest.raises(ValueError,match="Empty"):
        export(tmp_path,"positives",[])


def test_seven_direct_steps_before_pair_union():
    sp = np.array([0,1,1,0,2,1,1,2])
    g = np.array([0,0,1,0,1,0,2,3])
    genes = np.array([0,1,3,2,4])
    choice = np.full((5,3),-1,int)
    choice[1,2] = 4
    choice[2,2] = 7
    yes = np.zeros_like(choice,bool)
    yes[2,2] = True
    op = Opportunities(sp,g,genes,choice,yes)
    i = np.array([0,6,5,0,1,1,3])
    j = np.array([6,0,7,7,7,4,7])
    assert op.stage(i,j).tolist() == list(range(7))
    choice[4,1] = 6
    with pytest.raises(ValueError, match="Invalid"):
        Opportunities(sp,g,genes,choice,yes)


def test_directed_trace_and_force():
    t = dict(x=np.array([0,0,1,3]),y=np.array([1,3,0,0]),
             found=np.array([0,1,0,0]), evalue=np.array([1,1e-6,1e-5,1e-4]))
    hit,a,b = directed(t,4,np.array([1,3]),np.array([0,0]))
    assert (hit.tolist(),a.tolist(),b.tolist()) == ([False,True],[True,False],[False,True])
    # An unrequested direction can pass even if the nominated one fails.
    assert availability(np.array([0,5]),np.array([4,3]),a,b).tolist() == [1,2]
    for fwd in (np.array([5,5]),np.array([3,6])):
        with pytest.raises(ValueError,match="disagree"):
            availability(fwd,np.array([1,1]),a,b)
    with pytest.raises(ValueError,match="Absent"):
        directed(t,4,np.array([0]),np.array([2]))


def test_flow_rows_count_observations_once():
    hit,level = np.array([0,1,1,1,0]),np.array([0,6,6,6,0])
    state = np.array([1,1,2,3,0])
    rows = list(aggregate(hit,level,state,POSITIVE,np.array([0,2,2,2,0])))
    assert rows[0]["lost_tp"] == rows[0]["missed_both"] == 1
    assert rows[1]["added_tp"] == rows[1]["lost_tp"] == rows[1]["retained_tp"] == 1
    assert rows[1]["stage"] == "hit" and rows[1]["forced"] == "available"
    with pytest.raises(ValueError, match="uncalled"):
        list(aggregate(hit,level,state,NEGATIVE))
    assert list(aggregate(hit[:0],level[:0],state[:0],NEGATIVE)) == []
