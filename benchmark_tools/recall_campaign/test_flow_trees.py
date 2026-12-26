from types import SimpleNamespace
import numpy as np
import pytest
from flow_trees import roster,encode


def test_unique_roster_excludes_assigned_copies():
    g=np.array([0,1,2,3,3,4,5])
    sp=np.array([1,0,0,1,2,2,1])
    a=np.array([0,0,1,2,2,2,2])
    b=np.array([0,0,0,1,1,1,1])
    parts=dict(shattered=np.ones(7,bool),G2=a,H2=b,C2=a)
    assert roster(parts,g,sp)==[((0,1),["G2","C2"]),((0,1,2),["H2"]),((5,6),["G2","H2","C2"])]


def test_within_root_calls_only():
    raw=SimpleNamespace(root_groups=[["b","c"],["a"]],
                        ortholog_pair_confidence=[("b","a","high"),("c","b","low")])
    args=({"a":0,"b":1,"c":2},(0,1,2),np.arange(3))
    roots,encoded=encode(*args,raw)
    assert roots.tolist()==[0,1,1] and encoded.tolist()==[10]
    raw.root_groups=[["a","b"]]
    with pytest.raises(ValueError,match="Lost genes"):
        encode(*args,raw)
