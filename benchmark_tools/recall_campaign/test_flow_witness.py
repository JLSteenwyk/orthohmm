import numpy as np
from flow_witness import witnesses,rec


def test_different_copies_in_third_taxon_with_both_extra_arcs():
    sp=np.array([0,1,2,2,3])
    g=np.arange(len(sp))
    # x,y favor u,v respectively; u and v both favor x,y. Fifth gene is a triangle.
    h=rec.Leaders(np.array([0,3,6,8,10,12]),np.array([1,2,4,0,3,4,0,1,0,1,0,1]),
                  np.ones(12),np.zeros(12))
    def values():
        return witnesses(sp,g,h,np.array([1]))[0].tolist()
    assert values()==[2,1,1,1,1,1,1,1,1]
    h.runner_up[7]=1.
    assert values()==[2,1,1,1,1,1,1,0,1]
    h.runner_up[1]=1.
    assert values()==[2,1,1,1,1,0,0,0,0]
    h.runner_up[3]=1.
    g[4]=0
    assert values()==[1,1,0,1,0,0,0,0,0]
