import numpy as np
from joint_witness import reserve,safest


def test_connected_conflicts_block_whole_source_and_no_transitive_pair():
    # 0,1 were a single source before any new calls.
    g = np.array([0,0,2,3,4,5,6],np.int32)
    win = np.array([2],np.int64)
    rival = np.array([1*7+3,3*7+4,5*7+6],np.int64)
    new,extra,joins,lost = reserve(g,[win,rival])
    assert new[0]==new[1]==new[2] and new[3]!=new[4]
    assert joins==lost==2
    assert extra.tolist()==[2,41]
    assert reserve(g,[])[1].size==0


def test_whole_rule_ties_and_gates():
    def row(name,pass_gate,delta):
        return dict(experiment=name,point_gate=str(pass_gate),mean_F1=str(.82+delta),d_mean=str(delta))
    tests = [row("overlap_excess_repartition_all",True,.03),row("overlap_seq_intact_all",False,.04),
             row("overlap_raw_intact_all",True,.001),row("overlap_excess_intact_all",True,.001)]
    assert safest(tests,"overlap")=="overlap_excess_intact_all"
    assert safest(tests,"disjoint") is None
