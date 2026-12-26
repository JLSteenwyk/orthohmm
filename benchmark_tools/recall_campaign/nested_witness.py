"""R478. Two native edges spanning nested, NOT identical, species splits."""
import os
import sys

import numpy as np
from numba import njit

import internal_consensus as policy
from common import REC,digest,timed,write
from flow_capacity import ceiling
from reference import Dataset,contains
from report import table
from scores import Outcome
from screen_combine import cache
from screen_inparalogs import addition

FIELDS = ("keys","left","right","votes","possible","blocked","open_slots")


@njit(cache=True)
def paths(groups,sp,tree,order,offset,pointers,targets,occupied,cap):
    n = len(sp)
    rows = []
    idx = np.full(n,-1,np.int32)
    # A leaf-only LCA table can still index all internal ancestors.
    seen = np.full(int(tree.max())+1,-1,np.int64)
    for tag in range(len(offset)-1):
        genes = order[offset[tag]:offset[tag+1]]
        m = len(genes)
        if m<3 or m>cap:
            continue
        for i in range(m):
            idx[genes[i]]=i
        edge = np.zeros((m,m),np.bool_)
        for i in range(m):
            a = genes[i]
            for j in range(pointers[a],pointers[a+1]):
                b = targets[j]
                if groups[b]==tag:
                    edge[i,idx[b]]=True
                    edge[idx[b],i]=True
        for i in range(m):
            a = genes[i]
            p = sp[a]
            for j in range(i+1,m):
                b = genes[j]
                q = sp[b]
                if p==q or edge[i,j]:
                    continue
                k = a*n+b
                node = tree[p,q]
                left = right = votes = total = conflicts = 0
                for w in range(m):
                    if not edge[i,w] and not edge[j,w]:
                        continue
                    c = genes[w]
                    r = sp[c]
                    if r==p or r==q:
                        continue
                    u,v = tree[p,r],tree[q,r]
                    lo = u!=node and v==node
                    hi = u==node and v!=node
                    if not ((lo and edge[i,w]) or (hi and edge[j,w])):
                        continue
                    total += 1
                    if edge[i,w] and edge[j,w]:
                        votes += 1
                        ancestor = u if lo else v
                        if seen[ancestor]!=k:
                            seen[ancestor] = k
                            if lo:
                                left+=1
                            else:
                                right+=1
                    elif lo:
                        conflicts += int(occupied[c,q] or occupied[b,r])
                    else:
                        conflicts += int(occupied[c,p] or occupied[a,r])
                if votes:
                    free = int(not occupied[a,q])+int(not occupied[b,p])
                    rows.append((k,left,right,votes,total,conflicts,free))
    z = np.empty((len(rows),7),np.int64)
    for i,row in enumerate(rows):
        for j in range(7):
            z[i,j]=row[j]
    return z


def assemble(groups,sp,tree,prior,cap=600):
    n = len(sp)
    if (not n or tree.ndim!=2 or tree.shape[0]!=tree.shape[1] or
            not np.issubdtype(tree.dtype,np.integer) or tree.dtype.kind=="u" or
            np.min(sp)<0 or np.max(sp)>=len(tree) or np.min(tree)<0 or
            np.max(tree)>=2*len(tree) or not np.array_equal(tree,tree.T)):
        raise ValueError("Inconsistent species ancestry")
    x,y = np.divmod(prior,n)
    if (len(groups)!=n or np.any(groups<0) or np.any(x<0) or np.any(x>=y)
          or np.any(np.diff(prior)<=0) or np.any(sp[x]==sp[y])):
        raise ValueError("Require sorted, cross-species, undirected pairs")
    occupied = ~policy.graph.vacant(sp,prior)
    ptr = np.r_[0,np.bincount(x,minlength=n).cumsum()]
    size = np.bincount(groups)
    order = np.argsort(groups,kind="stable")
    data = paths(groups,sp,tree,order,np.r_[0,size.cumsum()],ptr,y,occupied,cap)
    info = dict(zip(FIELDS,data[np.argsort(data[:,0])].T))
    k = info["keys"]
    if (np.any(np.diff(k)<=0) or contains(prior,k).any() or
         np.any((info["blocked"]+info["votes"])>info["possible"]) or
         np.any(info["left"]+info["right"]>info["votes"])):
        raise ValueError("Invalid path counts")
    return info,int(np.sum(size>cap))


@njit(cache=True)
def preference(keys,sp,h):
    n = len(sp)
    votes = np.zeros((len(keys),3),np.int32)
    for i,key in enumerate(keys):
        a,b = key//n,key%n
        for j in range(2):
            x,y = (a,b) if j==0 else (b,a)
            u = policy.graph.rec._find(sp,h,x,sp[y])
            if u<0:
                continue
            if h.target[u]==y and h.score[u]>h.runner_up[u]:
                votes[i,0]+=1
                votes[i,1]+=int(h.score[u]*.85>=h.runner_up[u])
            elif h.target[u]!=y and h.score[u]*.85>=h.runner_up[u]:
                votes[i,2]+=1
    return votes


def infer(groups,sp,tree,prior,h):
    z,skip = assemble(groups,sp,tree,prior)
    z["best"],z["margin"],z["rival"] = preference(z["keys"],sp,h).T
    return z,skip


def scopes(z):
    left,right = z["left"],z["right"]
    return dict(any=z["votes"]>=1,multiple=left+right>=2,both=(left>0)&(right>0),
            no_conflict=z["blocked"]==0,unanimous=z["votes"]==z["possible"],
            reciprocal=z["best"]==2,one_sided=z["best"]>0,clear=z["rival"]==0,
            vacant=z["open_slots"]==2)


def run(dest):
    dest.mkdir()
    policy.graph.validate()
    clock = {}
    with timed(clock,"load"):
        d = Dataset("qfo")
        base = cache(d,"R135","phy")
        g,prior = base["groups"],base["keys"]
        guide = policy.cc.mapping(d)
        metadata = cache(d,"R201","prior")
        h = policy.graph.Leaders(*(metadata[k] for k in ("offset","target","score","runner")))
    with timed(clock,"witnesses"):
        z,over = infer(g,d.sp,guide,prior,h)
        if over:
            raise ValueError("Partial parent coverage")
        np.savez_compressed(dest/"paths.npz",**z)
    with timed(clock,"capacity"):
        rows = []
        previous = cache(d,"R325","rules")
        used = np.union1d(previous["A"],previous["N"])
        masks = {**scopes(z),"outside_AN":~contains(used,z["keys"]),"in_N":contains(previous["N"],z["keys"])}
        for r in d.refs:
            before = Outcome(r,pairs=prior)
            for channel,test in masks.items():
                extra = z["keys"][test]
                after = addition(r,before,extra)
                gain = ceiling(r,before,contains(extra,r.keys))
                shift = after.change(before)
                if gain["available"]!=shift["added_tp"]:
                    raise ValueError("Coverage discrepancy")
                rows.append(dict(endpoint=r.name,channel=channel,additional=len(extra),
                                 **gain,**after.summary,**shift))
        table(dest/"bounds.tsv",rows)
    write(dest/"verified.json",dict(dataset="qfo",job=os.environ["SLURM_JOB_ID"],clock=clock,
          code=digest(__file__),over=over,files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
