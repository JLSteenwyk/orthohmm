"""Restrict sequence splits to strong evidence of two independently conserved lineages."""
from dataclasses import dataclass

import numpy as np

from partition import cuts


@dataclass(frozen=True)
class Policy:
    name:str
    share:int=2
    rate:float=.5
    span:float=0.
    child:float=0.
    ratio:float=1.01
    only_root:bool=False
    independent:bool=False
    max_burden:float=np.inf


def duplication(tree,policy):
    shared=tree["shared"]
    minor=tree["minor"]
    score=tree["score"]
    overlap=(shared>=policy.share)&(shared>=policy.rate*tree["total"])&(shared>=policy.span*tree["union"])
    supported=(tree["ratio"]<=policy.ratio)&(tree["count"]<=policy.max_burden*tree["union"])
    if policy.child>0:
        # Leaves are assigned infinite support. Internal heights reflect
        # linkage of independent copies, not parent alignment quality.
        h=np.concatenate((np.full(len(tree["active"]),np.inf),score))
        supported&=np.minimum(h[tree["left"]],h[tree["right"]])>=policy.child
    if policy.independent:
        supported&=(minor>=3)&(tree["union"]>=4)
    return overlap&supported


def partition(base,tree,policy):
    cut=duplication(tree,policy)&~tree["shattered"]
    labels=cuts(len(base),tree["left"],tree["right"],cut,not policy.only_root)
    active=tree["active"]
    use=(active>=0)&(active<tree["offset"])
    return np.where(use,labels+len(base),base)


def policies():
    for rate in (.25,.5,.75,1.):
        key=str(int(rate*100))
        for k in (2,3):
            for label,extra in (("all",{}),("root",dict(only_root=True)),("conserved",dict(child=1.)),
                                ("separate",dict(ratio=.75)),("clean",dict(child=1.,ratio=.75)),
                                ("supported",dict(independent=True)),("low",dict(max_burden=3.))):
                yield Policy(f"{label}_{key}_{k}",k,rate,**extra)


def rare_restore(base,tree,min_taxa,rate,shared,coverage,choice):
    # Here no initial calls are discarded. The tree scores exclude
    # self-hits. A zero-score boundary cannot support recovery.
    active=tree["active"]
    cut=((tree["shared"]>=shared)&(tree["shared"]>=coverage*tree["total"]))|(tree["score"]<=1e-12)
    labels=cuts(len(base),tree["left"],tree["right"],cut,True)
    where=active>=tree["offset"]
    group=tree["group"]
    count=np.zeros(int(max(group.max(initial=0)+1,active.max(initial=0)+1)),np.int32)
    species=np.zeros_like(count)
    np.maximum.at(count,group,tree["count"])
    np.maximum.at(species,group,tree["total"])
    use=where&(species[active]>=min_taxa)&(count[active]>=rate*species[active])
    if choice=="strict":
        # Subcomponents need replicated cross-species support.
        n=np.bincount(labels)
        use&=n[labels]>=3
    return np.where(use,labels+len(base),base)


def choices(base,tree):
    for p in policies():
        yield p.name,partition(base,tree,p)
    for taxa,rate in ((2,1),(2,2),(3,1),(5,1)):
        for k,coverage in ((1,0.),(2,0.),(2,.1),(2,.25),(3,.25),(3,.5)):
            label=f"rescue_{taxa}_{rate}_{k}_{coverage}"
            yield label,rare_restore(base,tree,taxa,rate,k,coverage,"all")
