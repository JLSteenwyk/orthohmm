import numpy as np

from contrast_mistakes import scope


def test_split_scope():
    # ((0,1),2),3. Only 1 is a same-side witness; 3 is outside the split.
    lca = np.array([[0,4,5,6],[4,1,5,6],[5,5,2,6],[6,6,6,3]])
    sp = np.array([0,2,1,2,3])
    partners = {0:[2,3,4],1:[2]}
    assert scope(sp,lca,partners,0,1)==dict(used=1,opposite=2,same_side=1,shared=1,private=0)
    assert scope(sp,lca,{0:[2]},1,0)["private"]==1
