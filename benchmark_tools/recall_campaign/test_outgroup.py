from io import StringIO
import numpy as np
import pytest
from Bio import Phylo

from graft import ancestral_table
from outgroup import choose, features, insert, policies


def setup():
    lca=ancestral_table(Phylo.read(StringIO("((a,b),c);"),"newick"),dict(enumerate("abc")))
    sp=np.array([0,1,2,0,1,0])
    g=np.array([0,0,0,3,3,5])
    triplets=[(0,3,10),(3,0,10),(1,4,10),(4,1,10),
              (5,0,6),(0,5,6),(0,2,6),(2,0,6),(2,1,6),
              (1,2,6),(3,2,5),(4,2,6),(5,2,4)]
    hits=tuple(np.asarray(x) for x in zip(*triplets))
    f=features(sp,np.zeros(len(g),int),np.arange(len(g)),g,lca,np.ones(len(g),int),hits)
    return f,g,sp,lca


def test_copy_transfer_only_to_taxa_outside_duplication():
    f,g,sp,lca=setup()
    take=list(choose(f,dict(policies(f))["whole"]))
    assert len(take)==1
    groups,keys=insert(f,g,sp,lca,take)
    assert groups.tolist()==[0,0,0,0,0,5]
    assert keys.tolist()==[2*6+3,2*6+4]


def test_outgroup_stars_do_not_invent_sibling_links():
    f,g,sp,lca=setup()
    single=list(choose(f,dict(policies(f))["all"]))
    star=list(choose(f,dict(policies(f))["all"],True))
    assert len(single)==1 and len(star)==2
    groups, keys=insert(f,g,sp,lca,star)
    assert groups.tolist()==[0]*6
    assert keys.tolist()==[1*6+5,2*6+3,2*6+4,2*6+5]
    with pytest.raises(ValueError):
        insert(f,g,sp,lca,star+star)


def test_reject_sources_with_unexpected_repeated_taxa():
    f,g,sp,lca=setup()
    sp[1]=sp[0]
    with pytest.raises(ValueError,match="Repeated species"):
        features(sp,np.zeros(len(g),int),np.arange(len(g)),g,lca,np.ones(len(g),int),())
