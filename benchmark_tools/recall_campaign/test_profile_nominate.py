import numpy as np
from profile_nominate import K,index,rank,pack


def test_profiles_respect_limits_self_taxa_and_order():
    seq=np.tile(np.array([0,1,2,3,4,1,2,0],np.uint8),8)
    length=np.repeat(np.int32(8),8)
    offsets=np.arange(8)*8
    masks=np.array([[1]]+[[2]]*6+[[1]],np.uint64)
    tok,starts,owner,pos,removed=index(seq,offsets,length,np.array([0,1,3]),8)
    assert removed==0 and len(owner)==40
    x=rank(offsets,length,masks,tok,starts,owner,pos)
    assert x[0][0].tolist()==[1,2,3,4,7,-1,-1,-1]
    assert not x[2].any()
    data=pack(*zip(x,x),masks)
    assert np.all(data["a"]<data["b"])
    assert data["ranks"][0].tolist()==[1,1,1,1]
    assert np.array_equal((masks[data["a"]]==masks[data["b"]]).ravel(),data["overlap"])
    assert np.all(data["priority"][data["ranks"]==K+1]==0)
    assert index(seq,offsets,length,np.array([0,1,3]),7)[-1]==40


def test_offsets_signed_in_merged_coordinates_and_no_bridging_words():
    seq=np.array([8,8,1,2,3,4,5,6,7,1,2,3,4,5,6,7,8],np.uint8)
    length=np.array([9,7,1],np.int32)
    offsets=np.array([0,9,16])
    masks=np.array([[1],[2],[3]],np.uint64)
    tok,starts,owner,pos,_=index(seq,offsets,length,np.arange(3),10)
    x=rank(offsets,length,masks,tok,starts,owner,pos)
    assert tok[[7,8,14,15,16]].tolist()==[-1]*5
    assert x[0][0,0]==1 and not (x[0][-1]>=0).any()
    data=pack(*zip(x,x),masks)
    assert data["shifts"].tolist()==[[-2]*4]
