import numpy as np
from marker_span import cover,candidates,mincut


def test_edges_not_reused_and_budget_filled():
    spans = [np.array([0,1,2])]*201+[np.array([2,3])]*4
    chosen,occupied,count = cover(spans,4)
    assert mincut(4,spans[:200])==0
    assert count==3 and occupied==6 and len(set(chosen))==200
    assert mincut(4,[spans[i] for i in chosen])==3
    assert cover(spans,4,budget=5)[2]==2


def test_mask_and_cut_bound_when_hyperedges_overlap():
    sp = np.array([0,0,1,2,0,2,0,1])
    selected = candidates([[0,1,2,3],[4,5],[6,7]],sp,np.array([3,4,9,10,1,3,3,1]))
    assert selected==[[2,3],[4,5],[6,7]]
    spans = [sp[b] for b in selected]
    take,_,connected = cover(spans,3)
    assert take==[0,1,2] and connected==1 and mincut(3,spans)==2
