from itertools import combinations
import numpy as np
import pytest

import component_cost as h
from reference import Reference
from scores import Outcome
from test_closure_verify import balanced
from test_offer_counts import score


@pytest.mark.parametrize("task",["VGNC","SwissTrees","TreeFam-A","OrthoBench","Three Kingdoms"])
def test_marginal_whole_products(task):
    sp = np.arange(8,dtype=np.int32)%4
    n = len(sp)
    guide = balanced()
    ix = h.m.c.indexing(sp,guide)
    grouping = {0:{0,1,2,3},1:{4,5,6,7}}
    rows = [(k,x,y,True,False) for k,part in grouping.items() for x,y in combinations(sorted(part),2)]
    if task in ("SwissTrees","TreeFam-A"):
        rows.extend([(0,0,6,False,False),(1,2,7,False,False),(0,1,7,False,False)])
    r = Reference(task,rows,sp)
    r.groups = grouping
    r.owner = {a:i for i,genes in grouping.items() for a in genes}
    r.excluded = {0:{4,5},1:{3}}
    r.selected = set(r.owner)
    r.vgnc = r.owner
    for x,label in r.owner.items():
        r.species_labels[sp[x]].add(label)
    old = np.array([1,23])  # 0-1 TP, 2-7 FP
    g = np.array([0,0,1,2,3,4,5,1],np.int32)
    pre = Outcome(r,pairs=old) if r.qfo else Outcome(r,groups=g)
    for added in ([],[6],[6,15,37]):
        edges = np.sort(np.r_[old,np.array(added,np.int64)])
        maps,_ = h.m.c.represent(ix,sp,guide,edges)
        block,_,_,_ = h.m.summarize(ix,maps,g,old,4)
        native = h.m.c.f.cl.complete(sp,guide,edges,n*n)[0]
        post = Outcome(r,pairs=native) if r.qfo else Outcome(r,groups=block)
        hit = h.m.lookup(r,ix,maps,guide,block)
        bundle = h.charges(r,pre,block,ix,guide,maps,hit)
        foundation = h.a.foundation(r,pre)
        for want,mask in ((pre,np.zeros(n,bool)),(post,np.ones(n,bool))):
            assert h.a.reassemble(r,foundation["before"],bundle,mask)==score(want)
