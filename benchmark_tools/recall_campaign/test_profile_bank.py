import numpy as np
from profile_bank import select


def test_multi_taxon_profile_inputs_include_duplicated_taxa_and_full_clades():
    g=np.array([5,0,0,0,1,5,5,2,2])
    sp=np.array([1,0,1,2,2,0,0,1,1])
    ids,parts,info=select(g,sp)
    assert ids.tolist()==[0,5]
    assert [a.tolist() for a in parts]==[[1,2,3],[0,5,6]]
    assert info["high"][ids].tolist()==[1,2]
    assert info["taxa"][ids].tolist()==[3,2]
    assert info["masks"][ids].ravel().tolist()==[7,3]
    assert not select(g*0,sp*0)[1]
