import numpy as np
import pytest
import screen_root_challenge as s


def test_join_requires_tree_preserves_groups_and_not_closure():
    p=dict(x=np.array([0,1,2]),y=np.array([3,4,5]))
    groups=np.repeat(np.arange(6),2)
    allow={(l,k):np.array([True,k=="challenge",True]) for l in ("D","S","both") for
             k in ("strict","challenge")}
    calls={0:(True,np.array([6,7,18,19]),np.array([15,7,2,1],np.uint8)),
           1:(False,np.array([32]),np.array([3],np.uint8))}
    records={name:(g,x.tolist(),n,c["conflicts"]) for name,g,x,n,c in s.propose(p,groups,allow,calls)}
    assert len(records)==36
    g,x,n,c=records["D.challenge.preserve.guarded"]
    assert (x,n,c)==([6,7,18,32],2,1)
    assert list(g[::2])==[0,1,2,0,1,5]
    assert records["S.strict.preserve.agree"][1:]==([6,7],1,0)
    assert records["both.challenge.intact.guarded"][1:]==([6,7,18],1,0)
    assert records["both.challenge.preserve.high"][1:]==([6],2,1)
    assert all(n==0 for _,_,_,n,_ in s.propose(p,groups,allow,{}))
    p["x"][1]=0
    with pytest.raises(ValueError):
        list(s.propose(p,groups,allow,calls))
