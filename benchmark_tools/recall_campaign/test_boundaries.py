"""Non-overlap, alternate partitions, copy depth and positional word controls."""
from pathlib import Path
import subprocess

import numpy as np
import pytest

from adaptive_join import adaptive,features,Adaptive
from consensus import aligned
from rank_probe import take
from root_family import consistent
from scope import composition
from screen_boundaries import modes
from sparse_search import representatives,remainder


def test_remainder_avoids_singletons_from_copy_partition():
    groups=np.array([0,0,0,1,2,3,4,4,4])
    pre=np.array([0,0,0,1,2,2,3,3,3])
    sp=np.array([0,0,1,1,2,0,0,1,2])
    lengths=np.array([1,10,20,20,20,1,3,3,3])
    selected,priority,mask=representatives(groups,sp,lengths,2)
    assert list(selected)==[1,0] and list(priority)==[0,1]
    remaining,priority,mask=remainder(groups,pre,sp,lengths,2)
    assert list(remaining)==[2,3] and list(priority)==[3,2]
    assert list(mask[:,0])==[3,2]


def test_compatible_partition_requires_bijection():
    can=np.repeat([0,1,2,3],3)
    old=np.array([0,1,1,2,2,2,3,3,4,5,6,6])
    new=np.array([5,4,4,2,3,2,1,1,1,8,8,9])
    assert list(consistent(can,old,new))==[True,False,False,False]
    assert list(consistent(can,new,old))==[True,False,False,False]


def test_ancestral_overlap_and_majority():
    can=np.array([0,0,0,1,1,2])
    groups=np.array([0,0,1,2,2,3])
    sp=np.array([0,1,2,2,3,4])
    edges=dict(x=np.array([0,0,2,3]),y=np.array([3,5,5,5]))
    results={name:mask.tolist() for name,mask,_ in modes(
        groups,groups,can,sp,edges,composition(groups,sp)[-1])}
    assert results["intact"]==[False,False,False,True]
    assert results["ancestral"]==[False,True,True,True]
    assert results["majority"]==[True,True,False,True]


def test_adaptive_join_protects_multicopy_and_shattered_genes():
    groups=np.array([0,1,2,2,2,3])
    sp=np.array([0,1,2,2,2,3])
    size,rich,high,masks=composition(groups,sp)
    data=dict(x=np.array([0,1,0]),y=np.array([1,2,5]),pair=np.array([1,6,3]),
              score=np.ones(3),gap=np.full(3,.20),copy=np.ones(3),
              reciprocal=np.ones(3,bool),split=np.array([False,False,True]))
    v=features(groups,size,rich,high,data,np.full(len(groups),10))
    new,changed,n,delta=adaptive(groups,masks,size,data,v,Adaptive("test",low="average"))
    assert list(new)==[0,0,2,2,2,3] and n==1 and delta==1
    assert list(changed)==[True,True,False,False,False,False]


def test_key_joins_are_not_row_joins():
    keys=np.array([3,7,19])
    assert list(aligned(dict(keys=np.array([19,3]),x=np.array([10,1])),keys,"x"))==[1,0,10]
    with pytest.raises(ValueError):
        aligned(dict(keys=np.array([4]),x=np.array([2])),keys,"x")


def test_chemical_words_are_only_a_proposal(tmp_path):
    pytest.importorskip("orthohmm.search.secondary")
    from maskpilot import scorer
    lib=tmp_path/"probe.so"
    subprocess.run(["gcc","-std=c11","-shared","-O3","-fPIC","-fopenmp",
                    "-Wall","-Wextra","-Werror",str(Path(__file__).with_name("maskpilot.c")),
                    "-o",str(lib)],check=True)
    protein=np.arange(20,dtype=np.uint8)
    variant=protein.copy()
    variant[[0,3,5,9,13,16,19]]=[5,2,0,10,2,15,4]
    targets=take([protein,protein])
    query=take([protein,protein[:4],np.full(16,20,np.uint8),variant])
    for k in (4,5,6,7):
        expected=[0,-1,-1,0 if k>5 else -1]
        for threads in (1,2):
            assert scorer(lib,k,64)(query,targets,threads).tolist()==expected
        assert list(scorer(lib,k,1)(query,targets,1))==[-1]*4
