import numpy as np
import pytest

import co_lineage as co
import hierarchy


def pairs_of(guide,sp,w,mode="peak",shared=False):
    cluster,events = co.infer(guide,np.array(sp),np.array(w,float),mode,shared)
    return {tuple(sorted((i,j))) for u,v,*_ in events for i in u for j in v}


@pytest.mark.parametrize("mode",["peak","balanced"])
def test_copies_in_both_daughters_are_not_sibling_orthologs(mode):
    w = np.array([[0,1,.8,.6],[1,0,.6,.5],[.8,.6,0,1],[.6,.5,1,0]])
    sp = np.array([0,0,1,1])
    guide = [(2,[0,1])]
    expected = {(0,2),(0,3),(1,2),(1,3)}
    assert pairs_of(guide,sp,w,mode,True)==expected
    p = np.array([3,1,2,0])
    perm = pairs_of(guide,sp[p],w[np.ix_(p,p)],mode,True)
    assert {tuple(sorted((p[a],p[b]))) for a,b in perm}==expected
    w[0,1] = w[1,0] = .7
    assert pairs_of(guide,sp,w,mode)=={(0,2),(0,3)}
    w[0,3] = w[3,0] = .8
    assert not pairs_of(guide,sp,w,mode)


def test_orphans_cannot_chain_or_recruit_with_no_across_hit():
    sp = [0,0,0,1]
    guide = [(2,[0,1])]
    w = np.array([[0,1,.3,.9],[1,0,1,.5],[.3,1,0,.4],[.9,.5,.4,0.]])
    assert pairs_of(guide,sp,w)=={(0,3),(1,3)}
    w[1,3] = w[3,1] = 0
    assert pairs_of(guide,sp,w)=={(0,3)}
    x,events = co.infer(guide,np.array(sp),w,"peak",False)
    y,strict = hierarchy.infer(guide,np.array(sp),w,"peak")
    assert np.array_equal(x,y) and len(events)==len(strict)==1


def test_overlap_in_daughter_can_be_required():
    # Unresolved left side remains distinct; no arbitrary resolution.
    guide = [(4,[0,1,2]),(5,[4,3])]
    sp = [0,1,2,3]
    w = [[0,1,.3,.9],[1,0,1,.5],[.3,1,0,.4],[.9,.5,.4,0.]]
    assert pairs_of(guide,sp,w)=={(0,3),(1,3)}
    assert pairs_of(guide,sp,w,shared=True)=={(0,3)}
