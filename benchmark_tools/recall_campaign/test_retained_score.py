import numpy as np
from retained_score import variants


def test_resolution_requires_reciprocal_and_unanimous_strict_when_specified():
    bits = dict(keys=np.arange(6),unchanged=np.array([0,7,0,0,0,3]))
    for t in ("weak70","weak90"):
        bits[t+"_d1"] = np.array([7,0,0,1,7,0])
        bits[t+"_d2"] = np.array([7,0,0,3,3,7])
    free = bits["unchanged"]==0
    votes = dict(keys=bits["keys"][free],vote=np.array([2,2,2,1]),other=np.zeros(4))
    align = np.zeros((6,7))
    align[:,0] = .4
    align[3,3] = .2
    tree = dict(keys=bits["keys"],shadow=np.arange(6))
    rates = dict(complete=np.ones(6,bool),local=np.zeros(6))
    data = dict(variants(bits,free,votes,tree,dict(values=align),rates))
    assert len(data)==408
    assert data["weak70_both:strict:reciprocal"].tolist()==[0]
    assert data["union:certain:reciprocal"].tolist()==[0,3]
    assert data["intersection:possible:relative"].tolist()==[0,4]
