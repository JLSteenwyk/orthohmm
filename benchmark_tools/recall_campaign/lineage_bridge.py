"""R188. Ask whether a proposed whole-family join is supported across existing lineages."""
import numpy as np
from numba import njit
from graft import locations
import spaced_bridge as model


BASES=("winner_0.75_any","dual_0.75_any","dominant_0.5_any")


@njit(cache=True)
def called(x,y,n,native):
    key=min(x,y)*n+max(x,y)
    idx=np.searchsorted(native,key)
    return idx<len(native) and native[idx]==key


@njit(cache=True)
def check_side(a,b,native,lca,sp,genes,ptr,anchors):
    left=genes[ptr[a]:ptr[a+1]]
    right=genes[ptr[b]:ptr[b+1]]
    n=len(genes)
    repeated=0
    hidden=0
    absent=0
    conflict=0
    paralogs=0
    unanchored=0
    for i,x in enumerate(left):
        copy=False
        covered=anchors[x]
        for j,y in enumerate(left):
            if i==j:
                continue
            if sp[x]==sp[y]:
                copy=True
            elif called(x,y,n,native):
                if anchors[y]:
                    covered=True
                continue
            if i>j:
                continue
            paralogs+=1
            unanchored+=int(not anchors[x] and not anchors[y])
            # Only a conditional veto. Absence of a call is not an observed
            # duplication. Ask if treating it as one would preclude a join.
            node=lca[sp[x],sp[y]]
            for z in right:
                if lca[node,sp[z]]==node:
                    conflict+=1
                    break
        if not covered:
            absent+=1
        if not copy:
            continue
        repeated+=1
        if anchors[x]:
            continue
        # A shared outgroup does not independently support one of two copies.
        distinct=False
        for y in left:
            if not anchors[y] or not called(x,y,n,native):
                continue
            exclusive=True
            for z in left:
                if z!=x and sp[z]==sp[x] and called(z,y,n,native):
                    exclusive=False
                    break
            if exclusive:
                distinct=True
                break
        if not distinct:
            hidden+=1
    return repeated,hidden,absent,conflict,paralogs,unanchored


@njit(cache=True)
def diagnostics(a,b,native,lca,sp,genes,ptr,anchors,loc):
    result=np.zeros((len(a),8),np.int64)
    for i in range(len(a)):
        p,q=a[i],b[i]
        code=lca[loc[p],loc[q]]
        result[i,0]=int(code!=loc[p] and code!=loc[q])
        for x,y in ((p,q),(q,p)):
            stats=check_side(x,y,native,lca,sp,genes,ptr,anchors)
            result[i,1]+=int(stats[0]>0)
            for j in range(6):
                result[i,2+j]+=stats[j]
    return result


def describe(base,g,sp,lca,native,f,sizes,masks):
    if np.any(np.diff(native)<=0):
        raise ValueError("Unsorted native pairs")
    (use,dual),=((m,dual) for key,m,dual in model.policies(f) if key==base)
    new,changed,additional,joins=model.assemble(f,use,dual,g,sizes,masks)
    x,y=f["x"],f["y"]
    kept=use&(new[x]==new[y])
    keys=np.unique(f["key"][kept])
    a,b=np.divmod(keys,len(g))
    if (joins!=len(keys) or len(np.unique(np.r_[a,b]))!=2*joins
            or sum(sizes[a]*sizes[b])!=additional or new.size!=changed.size):
        raise ValueError("One bridge must join exactly two disjoint groups")
    anchors=np.zeros(len(g),bool)
    anchors[x[kept]]=True
    anchors[y[kept]]=True
    perm=np.argsort(g,kind="stable")
    ptr=np.r_[0,np.cumsum(sizes)]
    loc=locations(g,sp,len(sizes),lca)
    checks=diagnostics(a,b,native,lca,sp,perm,ptr,anchors,loc)
    labels=("sister","dup_sources","copies","hidden","absent","conflict","paralogs","unanchored")
    return dict(a=a,b=b,n=sizes[a]*sizes[b],anchors=np.bincount(new[anchors],minlength=len(sizes))[
         np.where(sizes[a]>=sizes[b],a,b)],**dict(zip(labels,checks.T)))


def policies(f):
    single=f["dup_sources"]==0
    once=f["dup_sources"]<=1
    placed=f["sister"]>0
    consistent=f["conflict"]==0
    anchored=f["absent"]==0
    copies=f["hidden"]==0
    sampled=f["unanchored"]==0
    return dict(original=np.ones(len(single),bool),single=single,one_dup=once,
                placed=placed,consistent=consistent,anchored=anchored,unique_copies=copies,
                all_branches=sampled,one_placed=once&placed,one_consistent=once&consistent,
                one_anchored=once&anchored,coherent=consistent&copies&anchored,
                one_sampled=once&sampled,sampled_clades=sampled&placed,
                unsupported_copy_veto=single|(anchored&once&consistent))


def projection(g,f,take):
    parent=np.arange(g.max()+1)
    parent[f["b"][take]]=f["a"][take]
    touched=np.zeros(len(parent),bool)
    touched[f["b"][take]]=True
    touched[f["a"][take]]=True
    return parent[g],touched[g],int(f["n"][take].sum())
