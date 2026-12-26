from io import StringIO
import numpy as np
from Bio import Phylo
from graft import ancestral_table
from speciation_blocks import events, derive


def tree(s):
    return Phylo.read(StringIO(s+";"),"newick")


def branches(s):
    species=tree("((A,B),(C,D))")
    lca=ancestral_table(species,{i:k for i,k in enumerate("ABCD")})
    labels=[x.name for x in tree(s).get_terminals()]
    sp=np.array(["abcd".index(k[0]) for k in sorted(labels)])
    return dict(events(tree(s),{k:i for i,k in enumerate(sorted(labels))},sp,lca,range(len(sp))))


def test_exact_daughters_and_duplicated_outgroup():
    a=branches("((a,b),(a2,b2))")
    assert len(a)==2
    assert all(v["parallel"] and v["clean"] for v in a.values())
    assert a==branches("((b2,a2),(b,a))")
    normal=branches("((a,b),(c,d))")
    assert len(normal)==3 and sum(x["extends"] for x in normal.values())==2
    assert ((0,1),(2,3)) in normal
    # No overlap between daughters, but a/c already maps to the species root.
    assert len(branches("((a,c),(b,d))"))==2


def test_polytomy_excluded_not_resolved():
    v=branches("((a,b,a2),(c,d))")
    assert len(v)==2 and v[((0,1,2),(3,4))]["clean"]==0
    assert not branches("(a,b,c,d)")


def test_one_missing_tree_pair_excludes_whole_event():
    g=np.arange(4)
    root=np.zeros(4,int)
    data=dict(family=root,roots=root,pairs=np.array([2,3,6]))
    rbh=dict(x=np.array([0]),y=np.array([2]),evidence=np.array([[1.,.2,.1,3,0,1.]]))
    splits=[dict(area=4)]
    edges=[np.array([2,3,6,7])]
    f,keys,idx=derive(4,g,splits,edges,{"famsa":[data]},np.array([],int),rbh)
    assert not f["famsa"][0] and f["voted"][0]==1
    assert len(keys)==len(idx)==4
    data.update(pairs=keys)
    f,_,_=derive(4,g,splits,edges,{"famsa":[data]},np.array([],int),rbh)
    assert f["famsa"][0]
