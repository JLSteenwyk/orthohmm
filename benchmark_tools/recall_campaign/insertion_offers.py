"""R591. Cross-component cograph insertions from alternate HMM-context trees."""
import os
import sys

import numpy as np

import cotree_insertion as ct
import screen_margins as sm
from common import REC, HERE, digest, read, timed, write
from panel import rows
from report import table

mc = sm.mc
CHANNELS = ("guarded","m50","m90","agree50","agree90")


class Atoms:
    def __init__(self,g,prior,sp):
        self.n = len(g)
        self.sp = sp
        self.prior = prior
        self.unit = mc.cc.atoms(g,prior)
        self.genes = np.argsort(self.unit,kind="stable")
        self.size = np.bincount(self.unit,minlength=self.n)
        self.offset = np.r_[0,self.size.cumsum()]
        self.pos = np.empty(self.n,np.int32)
        self.pos[self.genes] = np.arange(self.n)-self.offset[self.unit[self.genes]]
        self.out = np.r_[0,np.bincount(prior//self.n,minlength=self.n).cumsum()]

    def members(self,unit):
        return self.genes[self.offset[unit]:self.offset[unit+1]]

    def tree(self,unit):
        genes = self.members(unit)
        adj = [0]*len(genes)
        for i,g in enumerate(genes):
            for k in self.prior[self.out[g]:self.out[g+1]]:
                h = k%self.n
                j = int(self.pos[h])
                if genes[j]!=h or self.sp[g]==self.sp[h]:
                    raise ValueError("Not a native atom")
                adj[i] |= 1<<j
                adj[j] |= 1<<i
        return ct.decompose(adj)


def orientation(space,keys):
    n,unit,size = space.n,space.unit,space.size
    a,b = np.divmod(keys,n)
    if (np.any(a<0) or np.any(a>=b) or np.any(b>=n)
            or np.any(np.diff(keys)<=0) or np.any(space.sp[a]==space.sp[b])):
        raise ValueError("Invalid auxiliary predictions")
    cross = unit[a]!=unit[b]
    # Every eligible vertex has a proposed edge to the entire opposite atom.
    x,y = a[cross],b[cross]
    directed = np.r_[x*n+unit[y],y*n+unit[x]]
    codes,counts = np.unique(directed,return_counts=True)
    v,guest = np.divmod(codes,n)
    keep = counts==size[guest]
    v,guest = v[keep],guest[keep]
    idx = unit[v].astype(np.int64)*n+guest
    order = np.argsort(idx,kind="stable")
    pairs,start,count = np.unique(idx[order],return_index=True,return_counts=True)
    return v[order],pairs,start,count


def products(space, vertices, guest):
    k = space.size[guest]
    x = np.repeat(vertices,k)
    off = np.repeat(np.cumsum(k)-k,k)
    y = space.genes[np.repeat(space.offset[guest],k)+np.arange(len(x))-off]
    return np.minimum(x,y).astype(np.int64)*space.n+np.maximum(x,y)


def proposals(space,keys):
    v,pairs,start,count = orientation(space,keys)
    n = space.n
    hosts,guests = np.divmod(pairs,n)
    tree,last = None,-1
    chosen = np.ones(len(v),bool)
    accepted = count.copy()
    for j in np.flatnonzero(count<space.size[hosts]):
        h = hosts[j]
        if h!=last:
            tree,last = space.tree(h),h
        ix = slice(start[j],start[j]+count[j])
        mask = sum(1<<int(k) for k in space.pos[v[ix]])
        selected = tree.select(mask)
        accepted[j] = selected.bit_count()
        chosen[ix] = [(selected>>int(i))&1 for i in space.pos[v[ix]]]
    if accepted.sum()!=chosen.sum():
        raise ValueError("Wrong neighborhood length")
    live = accepted>0
    a,b = hosts[live],guests[live]
    size = accepted[live]*space.size[b]
    added = products(space,v[chosen],np.repeat(b,accepted[live]))
    kept = sm.old_supported(space.unit,space.prior,keys)
    protected = np.ones(space.n,bool)
    protected[space.unit[~kept]] = False
    if (not mc.contains(keys,added).all() or mc.contains(space.prior,added).any()
            or len(added)!=size.sum() or np.any(a==b)):
        raise ValueError("New edges must be subsets of tree calls")
    out = dict(host=a,guest=b,count=size,keys=added,eligible=count[live],
               total=space.size[a]*space.size[b],retains=protected[a]&protected[b])
    return out,dict(eligible_orientations=len(count),eligible_contacts=(count*space.size[guests]).sum(),
             orientations=len(a),partial=(size<out["total"]).sum(),supported=len(added),
             unique=len(np.unique(added)),retained=out["retains"].sum())


def channels(d):
    _,stamps,source = sm.me.ledger(d.name,"R568")
    p,a = sm.me.checked(d,"core")
    q,b = sm.me.checked(d,"giant")
    if [a,b]!=stamps:
        raise ValueError("Changed event signals")
    keys,w,_ = mc.together(p,q,d.sp)
    guarded = sm.corroboration(d)
    mask = mc.contains(guarded,keys)
    return dict(guarded=guarded,m50=keys,m90=keys[w>=.90],
          agree50=keys[mask],agree90=keys[mask & (w>=.90)]),source


def run(ds,dest):
    dest.mkdir()
    clock,summary = {},[]
    with timed(clock,"signal"):
        d = mc.cm.ct.scope.ContextInput(ds)
        prior = mc.cache(d,"R135","phy")
        space = Atoms(prior["groups"],prior["keys"],d.sp)
        ref, = (r for r in rows(HERE/"R239_components.tsv") if r["dataset"]==ds and r["scope"]=="native")
        if np.sum(space.size>0)!=int(ref["components"]):
            raise ValueError("Changed components")
        signals,source = channels(d)
        all_keys = np.union1d(signals["guarded"],signals["m50"])
        x,y = np.divmod(all_keys,d.n)
        hit = sm.hit_count(x,y,mc.cache(d,"R201","prior"),d.n)
    for name in CHANNELS:
        with timed(clock,name):
            offer,record = proposals(space,signals[name])
            location = np.searchsorted(all_keys,offer["keys"])
            if not np.array_equal(all_keys[location],offer["keys"]):
                raise ValueError("Changed key dictionary")
            align = hit[location]
            pos = np.cumsum(offer["count"])-offer["count"]
            offer["lowest"] = np.minimum.reduceat(align,pos)
            offer["highest"] = np.maximum.reduceat(align,pos)
            np.savez_compressed(dest/(name+".npz"),**offer)
            summary.append(dict(channel=name,**record))
    table(dest/"census.tsv",summary)
    write(dest/"verified.json",dict(dataset=ds,clock=clock,job=os.environ["SLURM_JOB_ID"],
            source=source,code=digest(__file__),engine=digest(ct.__file__),
            prior=digest(REC/f"results/R135-{ds}/verified.json"),
            files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
