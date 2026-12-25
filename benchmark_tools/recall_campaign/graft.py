"""R018: join disjoint multicopy families; test speciation-compatible grafts."""
from dataclasses import dataclass
from itertools import combinations

import numpy as np
from numba import njit

from bridge import Join, group_support, unite


def ancestral_table(tree, species):
    leaves=[species[i] for i in range(len(species))]
    if set(leaves)!={t.name for t in tree.get_terminals()}:
        raise ValueError("Species tree does not match input")
    index={node:k for k,node in enumerate(sorted(tree.get_terminals(), key=lambda t:leaves.index(t.name))
                                          +tree.get_nonterminals(order="postorder"))}
    n=len(index)
    lca=np.full((n,n),-1,np.int32)
    for node,i in index.items():
        inside=[index[t] for t in node.find_clades()]
        lca[np.ix_(inside,inside)]=np.where(lca[np.ix_(inside,inside)]<0,i,lca[np.ix_(inside,inside)])
    if (lca<0).any() or not np.array_equal(lca,lca.T):
        raise ValueError("Incomplete LCA table")
    return lca


@njit(cache=True)
def locations(g,sp,n,lca):
    result=np.full(n,-1,np.int32)
    for i in range(len(g)):
        j=g[i]
        if result[j]<0:
            result[j]=sp[i]
        else:
            result[j]=lca[result[j],sp[i]]
    return result


@dataclass(frozen=True)
class Extension:
    name:str
    evidence:Join
    separate:bool=True
    cap:int=200
    subset:bool=False


def variants(phy):
    for name,j in (("reciprocal",Join("rbh")),("oneway",Join("either",False)),
                   ("dual",Join("two",False,support=2)),("pair",Join("pair",False,only_pair=True)),
                   ("best",Join("best",False,mutual_groups=True)),("gap",Join("gap",False,gap=.15)),
                   ("margin",Join("margin",False,gap=.15,copy=0.)),
                   ("gap_rbh",Join("both",True,gap=.15)),("strong",Join("strong",False,floor=1.,gap=.15)),
                   ("single",Join("all",False,avoid_split=False)),("close",Join("copy",False,copy=0.))):
        yield Extension(name,j,phy)
        if phy:
            yield Extension(name+"_overlap",j,False)
        else:
            yield Extension(name+"_overlap",j,False,cap=100)
    for label in ("best","mixed"):
        yield Extension("small_"+label,Join("side",False,mutual_groups=label=="best"),
                        separate=phy,subset=True)


def extend(groups, masks, size, data, rule, loc=None, lca=None):
    a,b,_=group_support(size,data,rule.evidence)
    if rule.subset:
        keep=np.minimum(size[a],size[b])<=2
        a,b=a[keep],b[keep]
    where=loc.copy() if rule.separate else None
    ancestors=lca if rule.separate else None
    roots,changed,pairs=unite(a,b,size,masks,rule.evidence.only_pair,where,ancestors,rule.cap)
    return roots[groups], changed[groups], pairs, int((roots!=np.arange(len(roots))).sum())
