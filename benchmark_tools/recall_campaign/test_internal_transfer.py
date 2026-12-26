import numpy as np
from internal_transfer import guard,combine


def test_assignment_merges_only_unique_actions():
    choices = {k:np.array(v) for k,v in dict(A=[1,2],N=[2,3],T=[1,3,4]).items()}
    counts = np.array([[[1,1,1]],[[0,0,0]],[[2,0,0]]])
    choices["H"] = guard(choices["T"],counts)
    assert choices["H"].tolist()==[4]
    values = {k:(ids.tolist(),n) for k,ids,n in combine(choices)}
    assert len(values)==12
    assert values["ANT"]==([1,2,3,4],3)
    assert values["ANH"]==([1,2,3,4],1)
