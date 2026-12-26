import numpy as np
from profile_context import selected


def test_each_identical_family_is_reconciled_once_in_a_given_context():
    g=np.repeat(np.arange(4),2)
    z=dict(x=np.array([0,1]),y=np.array([1,3]),overlap=np.array([True,False]),
           raw=np.full(2,45.),sequence=np.full(2,29.),reverse=np.array([0.,34.]),
           coverage=np.ones(2),seq_coverage=np.ones(2))
    for name in ("eligible","top_one","both","reciprocal","simple","separate"):
        z[name]=np.ones(2,bool)
    for tag in ("raw","seq","excess"):
        for scope in ("disjoint","overlap","all"):
            z[scope+"_"+tag]=np.ones(2)
    assert selected(g,z)==[((0,1,2,3),["overlap_raw","overlap_excess","overlap_seq"]),
                            ((2,3,6,7),["disjoint_raw","disjoint_seq"])]
