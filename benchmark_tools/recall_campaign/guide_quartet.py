"""R488. Informative crossed-species quartets within two complementary sources."""
from collections import defaultdict
from itertools import combinations
import os
import sys
import numpy as np
from numba import njit

import verify_spaces as probe
from common import REC,digest,task_cpus,timed,write
from family_space import compact
from reference import Dataset,contains
from report import table
from screen_combine import cache
from screen_graft import mapping
from screen_islands import controls


FIELDS = ("unresolved","same_split","missing_score","tied","guide","source","other",
          "guide_strong","source_strong","other_strong")


def depths(lca,taxa):
    # Reconstruct heights even with input restricted to the leaves.
    if (len(lca)<taxa or np.any(np.diag(lca)[:taxa]!=np.arange(taxa))
            or not np.array_equal(lca,lca.T) or lca.min()<0):
        raise ValueError("Invalid species LCA")
    matrix=lca[:taxa,:taxa]
    clades = [set() for _ in range(int(matrix.max())+1)]
    for i,row in enumerate(matrix):
        for node in row:
            clades[node].add(i)
    coverage = [c for c in clades if c]
    if any(a&b and not (a<=b or b<=a) for a,b in combinations(coverage,2)):
        raise ValueError("Incompatible species tree")
    depth = np.array([sum(x<c for c in coverage) for x in clades],np.int32)
    return depth[matrix]


def representatives(g,sp,lengths,wanted):
    take = np.flatnonzero(np.isin(g,np.unique(wanted)))
    row = take[np.lexsort((take,lengths[take],sp[take],g[take]))]
    width = int(sp.max())+1
    label = g[row].astype(np.int64)*width+sp[row]
    _,start,count = np.unique(label,return_index=True,return_counts=True)
    # Stable lower median, including ties, in gene index order.
    rep = row[start+(count-1)//2]
    genes = defaultdict(list)
    for i in rep:
        genes[g[i]].append(i)
    return genes


def retained(old,g,islands):
    dest = np.full(int(old.max())+1,-1,np.int64)
    dest[old]=g
    if not np.array_equal(dest[old],g):
        raise ValueError("Source split")
    active = np.flatnonzero(dest>=0)
    repeated = np.bincount(dest[active])[dest[active]]>1
    chosen = set(g[islands])
    parts = defaultdict(list)
    for i in active[repeated]:
        if dest[i] not in chosen:
            parts[dest[i]].append(i)
    links = [(a,b,p) for p in sorted(parts) for a,b in combinations(parts[p],2)]
    a,b,parent = np.asarray(links,dtype=np.int64).reshape(-1,3).T
    return {"a":a,"b":b,"parent":parent}


def pairs(group,sp,representative,native):
    genes = np.asarray(representative[group],np.int64)
    if len(genes)<2:
        return genes,np.empty((0,2),np.int32)
    if len(np.unique(sp[genes]))!=len(genes):
        raise ValueError("Repeated taxon")
    x,y = np.triu_indices(len(genes),1)
    a,b = genes[x],genes[y]
    valid = contains(native,np.minimum(a,b)*len(sp)+np.maximum(a,b))
    return genes,np.column_stack([x[valid],y[valid]]).astype(np.int32)


def panels(prior,g,sp,lengths,native,islands,proposals):
    data = {"retained":retained(prior,g,islands)}
    for name,info,_ in proposals:
        if name in data:
            raise ValueError("Repeated panel")
        data[name] = dict(info)
    jobs = {}
    requested = []
    for active,collection in ((prior,["retained"]),(g,sorted(set(data)-{"retained"}))):
        left = np.concatenate([data[k]["a"] for k in collection])
        right = np.concatenate([data[k]["b"] for k in collection])
        labels = np.unique(np.r_[left,right])
        chosen = representatives(active,sp,lengths,labels)
        within = {k:pairs(k,sp,chosen,native) for k in labels}
        for key in collection:
            record = data[key]
            record.update({tag:np.zeros(len(record["a"]),np.int64) for tag in FIELDS})
            for i,(a,b) in enumerate(zip(record["a"],record["b"],strict=True)):
                x,u = within[a]
                y,v = within[b]
                if not len(u) or not len(v):
                    continue
                genes = np.r_[x,y]
                if len(np.unique(sp[genes]))!=len(genes):
                    raise ValueError("Overlapping taxa")
                token = tuple(x),tuple(y)
                if token not in jobs:
                    r,c = np.triu_indices(len(genes),1)
                    first,second = genes[r],genes[c]
                    keys = np.minimum(first,second)*len(sp)+np.maximum(first,second)
                    requested.append(keys)
                    jobs[token] = (genes,u,v+len(x),r,c,keys,[])
                jobs[token][-1].append((key,i))
    wanted = np.unique(np.concatenate(requested)) if requested else np.empty(0,np.int64)
    if len(wanted)>10000000:
        raise ValueError("Exceeded comparison budget")
    return data,jobs,wanted


@njit(cache=True)
def compute(u,v,affinity,depth):
    votes = np.zeros(10,np.int64)
    for a,b in u:
        for x,y in v:
            p = depth[a,b]+depth[x,y]
            q = depth[a,x]+depth[b,y]
            r = depth[a,y]+depth[b,x]
            best = max(p,q,r)
            if int(p==best)+int(q==best)+int(r==best)!=1:
                votes[0]+=1
                continue
            if p==best:
                votes[1]+=1
                continue
            l = affinity[a,b]+affinity[x,y]
            m = affinity[a,x]+affinity[b,y]
            n = affinity[a,y]+affinity[b,x]
            if not np.isfinite(l+m+n):
                votes[2]+=1
                continue
            guide,other = (m,n) if q>r else (n,m)
            lead = max(l,guide,other)
            runner = max(min(l,guide),min(guide,other),min(l,other))
            if lead-runner<=1.e-12:
                votes[3]+=1
                continue
            idx = 4 if lead==guide else (5 if lead==l else 6)
            votes[idx]+=1
            if lead-runner>=np.log(1.15):
                votes[idx+3]+=1
    return votes


def apply(data,jobs,wanted,sp,lca,scores):
    depth = depths(lca,int(sp.max())+1)
    if not len(jobs):
        return
    directions = (wanted,wanted%len(sp)*len(sp)+wanted//len(sp))
    affinity = np.zeros(len(wanted))
    for keys in directions:
        slot = np.searchsorted(scores["keys"],keys)
        if np.any(slot>=len(scores["keys"])) or not np.array_equal(scores["keys"][slot],keys):
            raise ValueError("Missing scores")
        positive = scores["score"][slot].astype(float)
        affinity[positive<=0] = -np.inf
        affinity += .5*np.log(np.maximum(positive,1e-30))
    for genes,x,y,r,c,keys,where in jobs.values():
        aa = np.zeros((len(genes),len(genes)))
        aa[r,c]=aa[c,r]=affinity[np.searchsorted(wanted,keys)]
        taxa = sp[genes]
        counts = compute(x,y,aa,depth[np.ix_(taxa,taxa)])
        if np.sum(counts[:7])!=len(x)*len(y) or np.any(counts[7:]>counts[4:7]):
            raise ValueError("Incomplete counts")
        for name,i in where:
            for k,v in zip(FIELDS,counts,strict=True):
                data[name][k][i]=v


def describe(data):
    for key,v in data.items():
        seen = v["guide"]+v["source"]+v["other"]
        yield dict(panel=key,edges=len(v["a"]),voting=int((seen>0).sum()),
                   supports=int((v["guide"]>v["source"]).sum()),
                   rejects=int((v["source"]>v["guide"]).sum()),
                   **{k:int(v[k].sum()) for k in FIELDS})


def run(name,dest):
    probe.validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"load"):
        d = Dataset(name)
        prior = controls(d)[3]
        _,db,sp,_ = probe.prepare(name)
        if not np.array_equal(d.sp,sp) or list(d.ids)!=list(db.ids):
            raise ValueError("Input order mismatch")
        arm = cache(d,"R135","phy")
        g = compact(arm["groups"])
        proposals = list(probe.proposals(g,sp,cache(d,"R186","phy")))
        lca = mapping(d)
    with timed(clock,"observability"):
        data,jobs,wanted = panels(prior,g,sp,db.lengths,arm["keys"],arm["islands"],proposals)
        print(len(jobs),len(wanted),flush=True)
    with timed(clock,"hmm"):
        scores = probe.rescore(db,sp,wanted,task_cpus())
        check = cache(d,"R190","evidence")
        overlap,i,j = np.intersect1d(scores["keys"],check["keys"],return_indices=True)
        if not len(overlap) or not all(np.array_equal(scores[k][i],check[k][j]) for k in ("score","evalue")):
            raise ValueError("Prior evidence changed")
    with timed(clock,"votes"):
        apply(data,jobs,wanted,sp,lca,scores)
        table(dest/"support.tsv",list(describe(data)))
        np.savez_compressed(dest/"details.npz",**{tag+"_"+k:v for tag,info in data.items() for k,v in info.items()})
    write(dest/"verified.json",dict(dataset=name,job=os.environ["SLURM_JOB_ID"],code=digest(__file__),
            kernel=digest(probe.__file__),clock=clock,comparisons=len(wanted),overlap=len(overlap),
            files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
