from itertools import combinations

import numpy as np
import pytest

from reference import Reference
from scores import Outcome
import offer_counts as a


def score(o):
    return (*o.score,*(o.summary[k] for k in ("tp","fp","fn")))


@pytest.mark.parametrize("task",["OrthoBench","Three Kingdoms"])
def test_double_charges_and_uncertain_members(task):
    sp = np.arange(8)
    blocks = {0:{0,1,3},1:{2,4,5,6}}
    rows = [(k,x,y,True,False) for k,b in blocks.items() for x,y in combinations(sorted(b),2)]
    ref = Reference(task,rows,sp)
    ref.groups = blocks
    ref.owner = {v:k for k,b in blocks.items() for v in b}
    ref.excluded = {0:{5,6},1:{7}}
    ref.selected = set(ref.owner)
    g = np.array([0,1,0,1,2,3,2,3])
    z = dict(u=np.array([0,0,1,2,3]),v=np.array([1,2,2,3,3]))
    events = (a.ob if task=="OrthoBench" else a.busco)(ref,z,g)
    base = a.foundation(ref,Outcome(ref,groups=g))
    for sel in ([],[0],[1],[2],[3],[0,3],[4]):
        new,_ = a.p.join(g,z["u"][[i for i in sel if i!=4]],z["v"][[i for i in sel if i!=4]])
        mask = np.isin(np.arange(5),sel)
        assert a.reassemble(ref,base["before"],events,mask)==score(Outcome(ref,groups=new))


@pytest.mark.parametrize("task",["SwissTrees","TreeFam-A","VGNC"])
def test_native_macro_and_curated(task):
    sp = np.array([0,1,2,0,1,2])
    rows = [(0,0,1,True,False),(0,0,2,True,False),(1,3,4,True,False)]
    if task!="VGNC":
        rows.extend([(0,0,4,False,False),(1,1,3,False,False),(1,-1,5,True,False)])
    ref = Reference(task,rows,sp)
    ref.vgnc = {x:x//3 for x in range(6)}
    for key,label in ref.vgnc.items():
        ref.species_labels[sp[key]].add(label)
    keys = np.array([2,4,9,22])
    index = np.array([1,0,0,1])
    events = a.native(ref,keys,index)
    before = Outcome(ref,pairs=np.array([1]))
    base = a.foundation(ref,before)
    for i in range(4):
        mask = np.array([bool(i&1),bool(i&2)])
        calls = np.r_[1,keys[mask[index]]]
        assert a.reassemble(ref,base["before"],events,mask)==score(Outcome(ref,pairs=calls))
    with pytest.raises(ValueError):
        a.native(ref,keys[::-1],index)
