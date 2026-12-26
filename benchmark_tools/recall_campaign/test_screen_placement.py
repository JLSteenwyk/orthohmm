import numpy as np
from screen_placement import place,size_stats


def test_move_all_members_of_nonanchor_components_without_relabel_confusion():
    g=np.array([1,1,1,1,2,2])
    z=dict(atom=np.array([0,0,2,2,4,4]),gene=np.array([2]),target=np.array([2]),
           anchor=np.array([-1,0,4,-1,-1,-1]),old_size=np.bincount(g,minlength=6),
           size=np.array([2,0,2,0,2,0]))
    new,n,moved=place(g,z,np.array([True]),False)
    assert new.tolist()==[0,0,4,4,4,4] and n==1 and moved==2
    c=size_stats(g,new,dict(all_pairs=7),dict(all_pairs=7))
    assert c["lost_memberships"]==c["added_memberships"]==4
    assert place(g,z,np.array([True]),True)[0].tolist()==[0,0,2,2,4,4]
