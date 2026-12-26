import pytest
import numpy as np
import tree_inventory as inv


def test_tree_to_cluster_by_set():
    token={"2_0":0,"0_1":1,"1_2":2,"2_3":3}
    m,size,rich=inv.assign([["1_2"],["0_1","2_0","2_3"]],token,np.array([2,0,1,2]))
    assert inv.map_tree("(2_3:1,2_0:1,0_1:1);",token,m,size)==1
    for tree in ("(1_2:2,2_3:1,2_0:1);","(2_3:1,2_0:1);","(2_3:1,2_0:1,2_0:1);"):
        with pytest.raises(ValueError):
            inv.map_tree(tree,token,m,size)
    use,miss=inv.classify(size,rich,np.array([-1,-1]))
    assert list(use)==list(miss)==[False,True]
    for rows in ([["0_1","2_0"]],[["2_0","0_1"],["2_0","2_3","1_2"]]):
        with pytest.raises(ValueError):
            inv.assign(rows,token,np.array([2,0,1,2]))
