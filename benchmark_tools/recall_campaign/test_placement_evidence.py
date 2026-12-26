import io
from Bio import Phylo
import numpy as np
from placement_evidence import depths,fits,contrast


def test_unique_placement_by_tree_and_alignment():
    tree=Phylo.read(io.StringIO("((A,B),(C,D));"),"newick")
    depths_matrix=depths(tree,{k:i for i,k in enumerate("ABCD")})
    assert fits({0,1},{2,3},depths_matrix)
    assert not fits({0,1},{1,3},depths_matrix)
    assert not fits({0,2},{1,3},depths_matrix)
    sp=np.array([0,1,0,2,3])
    sim=np.zeros((5,5))
    sim[0,2]=sim[2,0]=.9
    sim[[0,2],1]=.75
    sim[[0,2],3]=.5
    a=contrast([0,1],[2,3,4],0,sp,sim,depths_matrix)
    assert a[:4]==(2,True,True,True)
    assert np.allclose(a[4:],[.9,.15,.25,1])
    assert a==contrast([2,3,4],[0,1],0,sp,sim,depths_matrix)
    b=contrast([0],[2,3,4],0,sp,sim,depths_matrix)
    assert not b[1] and b[-2]==-1.
