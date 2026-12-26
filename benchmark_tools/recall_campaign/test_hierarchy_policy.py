import numpy as np
from hierarchy_policy import views,tests as choices


def test_distinguishes_outside_group_and_split():
    g = np.array([0,0,1,1,2])
    lineage = np.array([0,1,0,3,0])
    subset = np.array([1,1,1,0,1],bool)
    flags = dict(views(g,lineage,np.array([0,2]),np.array([4,4]),subset))
    assert flags["all"].tolist()==[True,True]
    assert flags["contained"].tolist()==[False,True]
    assert flags["intact"].tolist()==[False,False]


def test_earlier_ambiguity_and_support():
    h = np.array([True,False])
    z = dict(keys=np.array([1,2]),lineage=np.zeros(3,int),gap=np.array([.3,.6]),
             floor=np.array([.05,.3]),direct=~h,both=~h,tree=h,rbh=~h)
    rows = dict(choices(np.arange(3),z,np.ones(3,bool)))
    assert len(rows)==45
    assert rows["floor:either:intact"].tolist()==[False,True]
    assert rows["local:tree:all"].tolist()==[True,False]
