"""R596. Where can common HMM neighbors propose a missed positive direction?"""
import os
import sys

import numpy as np
from numba import njit
from scipy.sparse import csr_matrix

import residual_search as rs
from common import HERE, REC, WORKING, digest, read, timed, write
from panel import rows
from reference import contains
from report import table
from stages import checked

pair = rs.pair


def graph(x,y,w,n):
    # A link on either leg only proposes a direction, never substitutes a score.
    if np.any(w<=0) or not np.isfinite(w).all():
        raise ValueError("Invalid significant hits")
    keep = x!=y
    directed = csr_matrix((w[keep],(x[keep],y[keep])),shape=(n,n))
    if directed.nnz!=keep.sum():
        raise ValueError("Repeated directed hit")
    undirected = directed.maximum(directed.T)
    undirected.sort_indices()
    return undirected


@njit(cache=True)
def paths(query,target,sp,off,index,w):
    sizes = np.zeros((len(query),3),np.int32)
    peak = np.zeros(len(query))
    used = np.full(sp.max()+1,-1,np.int64)
    for k in range(len(query)):
        x,y = query[k],target[k]
        i,j = off[x],off[y]
        while i<off[x+1] and j<off[y+1]:
            a,b = index[i],index[j]
            if a==b:
                sizes[k,0]+=1
                peak[k] = max(peak[k],min(w[i],w[j]))
                t = sp[a]
                if t!=sp[x] and t!=sp[y]:
                    sizes[k,1]+=1
                    if used[t]!=k:
                        sizes[k,2]+=1
                        used[t]=k
                i+=1
                j+=1
            elif a<b:
                i+=1
            else:
                j+=1
    return sizes,peak


def prior(name,ds):
    path = REC/f"results/{name}-{ds}"
    job, = (r for r in rows(HERE/(name+"_jobs.tsv")) if r["dataset"]==ds)
    stamp = digest(path/"verified.json")
    meta = read(path/"verified.json")
    if (stamp!=job["sha256"] or meta["dataset"]!=ds or
            any(digest(path/k)!=v for k,v in meta["files"].items())):
        raise ValueError("Changed supplementary evidence")
    return path,stamp


def supplemental(d,t):
    q,z = t["x"],t["y"]
    labels = q.astype(np.int64)*d.n+z
    evidence,proof = {},{}
    for name,role,f in (("R011","global4",None),("R053","targeted","novel.npz"),
                        ("R185","spaced","hits.npz")):
        folder,proof[name] = prior(name,d.name)
        if not f:
            evidence[role] = np.load(folder/"probe_rank.npy")>0
        else:
            with np.load(folder/f) as info:
                edge = info["x"].astype(np.int64)*d.n+info["y"]
                evidence[role] = contains(np.sort(edge),labels)
        if np.any(evidence[role] & (t["evalue"]>=.0001)):
            raise ValueError("Inconsistent HMM score")
    return evidence,proof


def collapse(t,other,idx,n):
    both = np.stack((idx,idx+n))
    fields = {name:z[both].any(axis=0) for name,z in other.items()}
    fields["hmm"] = np.any(t["found"][both]>0,axis=0)
    fields["forced"] = np.any(t["evalue"][both]<.0001,axis=0)
    fields["truncated"] = np.any((t["evalue"][both]<.0001)&(t["rank"][both]>100),axis=0)
    fields["recoverable"] = fields["forced"] & ~fields["hmm"]
    fields["after_prior"] = fields["recoverable"] & ~fields["targeted"]
    fields["after_all"] = fields["after_prior"] & ~fields["spaced"] & ~fields["global4"]
    return fields


def analyze(d,t,evidence,graph_full,clock):
    out,inputs = [],pair.strata.controls(d)
    all_native = pair.native(d) if d.name=="qfo" else None
    old = pair.cache(d,"R135","phy")
    n = len(t["x"])//2
    keys = t["x"][:n].astype(np.int64)*d.n+t["y"][:n]
    ctl = {v["endpoint"]:v for v in rows(HERE/"R330_scores.tsv") if v["dataset"]==d.name and v["mode"]=="phy"}
    for r in d.refs:
        with timed(clock,r.name):
            if not r.present.all():
                raise ValueError("Missing gene")
            idx = np.searchsorted(keys,r.keys)
            if not np.array_equal(keys[idx],r.keys):
                raise ValueError("Incorrect keys")
            modes = collapse(t,evidence,idx,n)
            if not np.array_equal(modes["hmm"],pair.cache(d,"R005",r.name)["significant"]):
                raise ValueError("Changed direct support")
            if r.qfo:
                oh = pair.Outcome(r,pairs=old["keys"])
                of = pair.Outcome(r,pairs=all_native)
            else:
                oh = pair.Outcome(r,groups=old["groups"])
                of = pair.Outcome(r,groups=inputs["OF3_Orthogroups"])
            support,peak = paths(r.x,r.y,d.sp,graph_full.indptr,graph_full.indices,graph_full.data)
            if not np.array_equal(support[:,0]>0,peak>0):
                raise ValueError("Unexpected maximum")
            for scope,take in rs.masks(r,oh,of,ctl[r.name]):
                for name,flag in modes.items():
                    z = flag & take
                    counts = support[z]
                    out.append(dict(endpoint=r.name,scope=scope,channel=name,total=int(take.sum()),
                       direct=int(z.sum()),eligible=int((z & r.eligible).sum()),
                       relay=int(np.sum(counts[:,0]>0)),external=int(np.sum(counts[:,1]>0)),
                       replicated=int(np.sum(counts[:,2]>=2)),two_genes=int(np.sum(counts[:,0]>=2)),
                       cross_eligible=int(np.sum(z & r.eligible & (r.x!=r.y) & (d.sp[r.x]!=d.sp[r.y]) & (peak>0))),
                       strong_path=int(np.sum(z&(peak>=1.)))))
    return out


def run(ds,dest):
    pair.validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"input"):
        d = pair.Dataset(ds)
        root = REC/f"results/R003-{ds}"
        t = checked(root,"trace.npz","trace")
        stamp = read(root/"verified.json")
        if digest(d.checkpoint/"manifest.json")!=stamp["checkpoint"]:
            raise ValueError("Changed primary input")
        evidence,parents = supplemental(d,t)
    with timed(clock,"csr"):
        x,y,s = [np.load(d.checkpoint/f"hit_{k}.npy",mmap_mode="r") for k in ("queries","targets","scores")]
        sym = graph(x,y,s,d.n)
    result = analyze(d,t,evidence,sym,clock)
    table(dest/"support.tsv",result)
    write(dest/"verified.json",dict(dataset=ds,clock=clock,job=os.environ["SLURM_JOB_ID"],
       code=digest(__file__),parents=parents,primary=stamp["trace"],edges=sym.nnz//2,
       files={"support.tsv":digest(dest/"support.tsv")}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
