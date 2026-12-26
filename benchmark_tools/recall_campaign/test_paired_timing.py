import pytest
from paired_timing import plan, consistency


def entry(**kwargs):
    fields = dict(job="1",size="4",mode="phy",arm="candidate",launch_time="2",wall_s="1",search_data="h",
                  partition="a", output="b", native="c", tree="d", events="e", scientific_files="f",
                  evidence="g", edges="h", gene_trees="i", alignments="j")
    return {**fields, **kwargs}


def test_plan_binding_and_no_missing_required_controls():
    data = plan()
    assert len(data) == 36
    assert sum(row["optional_control"] for row in data) == 12
    assert all(row["block"] != "A" for row in data if row["optional_control"])


def test_no_overlap_and_consistent_cross_arm_search():
    a = entry()
    b = entry(job="2",launch_time="3",arm="control",output="old")
    consistency([a,b])
    for override in ({"job":"1"},{"launch_time":"2.999"},{"arm":"candidate"},{"search_data":"old"}):
        with pytest.raises(ValueError):
            consistency([a,{**b,**override}])
