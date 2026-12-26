import itertools
import numpy as np

from intact_limits import fractional,price,Outcome
from reference import Reference


def test_fractional_relaxation_bounds_every_legal_subset():
    c=np.array([67.,3.,99.])
    gain=np.array([9.,4.,8.,53.,22.])
    cost=np.array([0.,1.,0.,22.,5.])
    result=fractional(c,gain,cost)
    for flags in itertools.product((0,1),repeat=5):
        tp,fp=c[0]+gain@flags,c[1]+cost@flags
        if c[0]*fp>c[1]*tp:
            continue
        assert result["precision_max_recall"]>=tp/(c[0]+c[2])-1.e-12
        assert result["precision_max_f1"]>=2*tp/(c[0]+c[2]+tp+fp)-1.e-12
    assert fractional([10,0,96],gain,cost)["precision_max_recall"]==27/106


def test_refog_price_counts_errors_for_other_families_and_exclusions():
    g=np.array([0,1,1,2,0,0,2])
    r=Reference("OrthoBench",[("a",0,1,True,False),("b",2,3,True,False),
             ("b",3,6,True,False),("b",2,6,True,False)],np.arange(len(g)))
    r.groups={0:{0,1},1:{2,3,6}}
    r.excluded={0:{4},1:set()}
    r.weights=np.array([1.,.5])
    r.selected=set().union(*r.groups.values())
    before=Outcome(r,groups=g)
    now=Outcome(r,groups=np.where(g==1,0,g))
    n,w=price(r,g,np.array([1]),np.array([1]))
    assert n[0]==len(now.fp-before.fp)==5
    assert w[0]==sum(r.weights[f] for f,*_ in now.fp-before.fp)
