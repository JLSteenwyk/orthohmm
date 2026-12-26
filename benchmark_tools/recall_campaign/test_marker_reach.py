import numpy as np

from marker_reach import alternative,select


def test_marker_reach_masking_and_transfer():
    n = 5
    sp = np.tile(np.array([0,1,2,3,3]),3)
    names = [str(i) for i in range(len(sp))]
    seqs = {k:"AC" for k in names}
    groups = [list(range(i,i+n)) for i in range(0,len(sp),n)]
    owners = dict(zip(names,sp))
    families = [(str(i),tuple(names[t] for t in group)) for i,group in enumerate(groups)]
    assert not select(families,owners,seqs,list(range(4)))
    masked,stat = alternative(groups,names,sp,seqs)
    assert masked[0]==["0","1","2"] and not stat["admissible"]
    assert stat["masked"]==3 and stat["minimum_cut"]==0
    sp[3::5] = 2
    sp[1] = sp[6] = sp[11] = 0
    masked,stat = alternative(groups,names,sp,seqs)
    assert not stat["admissible"]


def test_marker_reach_known_strict():
    assert select([("a",("A","B","C"))],dict(A=0,B=1,C=2),dict(A="DD",B="DE",C="NN"),[0,1,2])
