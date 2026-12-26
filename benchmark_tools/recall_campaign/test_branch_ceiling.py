"""The HMM observations and the allowable orthology calls occupy different branches."""
from io import StringIO

from Bio import Phylo
import numpy as np

from branch_ceiling import local,reachable,traits
from graft import ancestral_table


def example():
    sp = np.array([0,1,2,0,1,3,0,1])
    g = np.array([0,0,0,1,1,2,3,3])
    lca = ancestral_table(Phylo.read(StringIO("(((a,b),c),d);"),"newick"),dict(enumerate("abcd")))
    return g,sp,traits(g,sp,lca),lca


def test_branch_ceiling_outgroup_membership_not_local_pair():
    base = example()
    q = np.array([0,4,2,4,3,0])
    t = np.array([3,1,3,2,6,0])
    link = local(*base,(q,t,np.array([2.,1.,9.,9.,1.,11.])))
    assert link["keys"].tolist()==[1]
    assert link["rows"].tolist()==[0,1]
    assert link["reciprocal"].tolist()==[True] and link["preferred"].tolist()==[False]
    x,y = np.array([1,3,4,3]),np.array([3,2,6,5])
    p = dict(reachable(x,y,*base,True,link))
    assert p["all"].tolist()==[False,True,False,False]
    assert p["shared_lca"].tolist()==[False,False,True,False]
    assert dict(reachable(x,y,*base,False,link))["all"].tolist()==[True,True,False,False]


def test_branch_ceiling_empty_and_foreign_taxa():
    base = example()
    link = local(*base,(np.array([0,5]),np.array([0,4]),np.array([1.,3.])))
    assert not len(link["keys"])
    assert link["offset"].tolist()==[0]
