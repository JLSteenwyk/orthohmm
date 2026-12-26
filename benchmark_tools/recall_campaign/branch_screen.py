"""R280. Graft an overlapping lineage only through a closer local sister copy."""
import os
import sys
import time

import numpy as np
from numba import njit

from branch_ceiling import traits,mapping,get_hits
from common import REC,digest,read,timed,write
from flow_compatibility import merge
from reference import Dataset,packed
from report import table
from screen_combine import cache
from screen_islands import controls
from screen_outgroup import score
from stress_cli import validate


def oriented(g,hits,link):
    # R279 allows different anchors in the two directions. Here x,y must agree.
    q,t,s = hits
    ok = np.repeat(link["preferred"],np.diff(link["offset"]))
    rows = link["rows"][ok]
    outgoing = link["direct"][ok]
    winners = link["preferred_hit"][ok]
    u,v = np.where(outgoing,q[rows],t[rows]),np.where(outgoing,t[rows],q[rows])
    keys,index = np.unique(u.astype(np.int64)*len(g)+v,return_inverse=True)
    def direction(yes):
        best = np.zeros(len(keys))
        top = np.zeros(len(keys),bool)
        np.maximum.at(best,index[yes],s[rows[yes]])
        top[index[yes&winners]] = True
        return best,top
    ab,p = direction(outgoing)
    ba,r = direction(~outgoing)
    keep = (ab>0)&(ba>0)
    x,y = np.divmod(keys[keep],len(g))
    return x,y,ab[keep],ba[keep],p[keep].astype(np.int8)+r[keep]


def sparse(hits,keep,n):
    q,t,s = hits
    use = keep[q]&keep[t]
    code = q[use].astype(np.int64)*n+t[use]
    order = np.argsort(code,kind="stable")
    k,start = np.unique(code[order],return_index=True)
    return k,np.maximum.reduceat(s[use][order],start)


def lookup(keys,scores,code):
    pos = np.searchsorted(keys,code)
    pos = np.minimum(pos,len(keys)-1)
    if not len(keys):
        return np.zeros(len(code))
    return np.where(keys[pos]==code,scores[pos],0.)


@njit(cache=True)
def outside(x,y,g,sp,lca,loc,start,targets):
    count = 0
    a = np.empty(0,np.int64)
    z = np.empty(0,np.int64)
    for step in range(2):
        if step:
            a = np.empty(count,np.int64)
            z = np.empty(count,np.int64)
        count = 0
        for i in range(len(x)):
            child = loc[g[y[i]]]
            for k in range(start[x[i]],start[x[i]+1]):
                j = targets[k]
                if g[j]==g[x[i]] and lca[sp[j],child]!=child:
                    if step:
                        a[count] = i
                        z[count] = j
                    count += 1
        if count>25000000:
            raise ValueError("Triple budget exceeded")
    return a,z


def anchored(g,sp,lca,info,prior,hits,link,lengths,invalid):
    n = len(g)
    x,y,xy,yx,top = oriented(g,hits,link)
    relevant = np.zeros(n,bool)
    relevant[x] = True
    i,j = np.divmod(prior,n)
    a,b = relevant[i],relevant[j]
    src,dst = np.r_[i[a],j[b]],np.r_[j[a],i[b]]
    start = np.r_[0,np.cumsum(np.bincount(src,minlength=n))]
    targets = dst[np.argsort(src,kind="stable")]
    rows,z = outside(x,y,g,sp,lca,info[-1],start,targets)
    relevant[y] = True
    relevant[z] = True
    key,value = sparse(hits,relevant,n)
    x,y = x[rows],y[rows]
    xz = lookup(key,value,x*n+z)
    yz = lookup(key,value,y*n+z)
    valid = (xz>0)&(xy[rows]>xz)&((yz==0)|(yx[rows]>yz))
    x,y,z,xz,yz,rows = (arr[valid] for arr in (x,y,z,xz,yz,rows))
    ratio = np.minimum(lengths[x],lengths[y])/np.maximum(lengths[x],lengths[y])
    margin = np.minimum(1-xz/xy[rows],1-yz/yx[rows])
    return dict(x=x,y=y,z=z,top=top[rows],direct=yz>0,
        sound=~invalid[g[x]]&~invalid[g[y]],ratio=ratio,margin=margin,
        affinity=np.sqrt(xy[rows]*yx[rows]))


@njit(cache=True)
def independent(n,code,order):
    seen = np.zeros(n,np.bool_)
    keep = np.zeros(len(code),np.bool_)
    for i in order:
        a,b = code[i]//n,code[i]%n
        if not seen[a] and not seen[b]:
            seen[a] = seen[b] = True
            keep[i] = True
    return keep


def choose(g,data,mask,several):
    n = len(g)
    take = np.flatnonzero(mask)
    x,y,z = (data[k][take] for k in ("x","y","z"))
    edge = g[x].astype(np.int64)*n+g[y]
    parents,inverse = np.unique(edge,return_inverse=True)
    eligible = np.ones(len(parents),bool)
    if several:
        low = np.full(len(parents),n)
        high = np.full(len(parents),-1)
        np.minimum.at(low,inverse,y)
        np.maximum.at(high,inverse,y)
        eligible = high>low
    weight = np.zeros(len(parents))
    np.maximum.at(weight,inverse,data["affinity"][take]*(1+data["margin"][take]))
    idx = np.flatnonzero(eligible)
    order = idx[np.lexsort((parents[idx],-weight[idx]))]
    keep = independent(n,parents,order)
    keys = np.unique(packed(y,z,n)[keep[inverse]])
    return keys,parents[keep]


def policies(g,sp,data):
    for agree,top in (("two",2),("one",1),("either",0)):
        for margin in (0.,.1,.25):
            common = (data["top"]>=top)&(data["margin"]>=margin)
            direct = common&data["direct"]
            for name,subset in (("indirect",common),("observed",direct),("clean",direct&data["sound"]),
              ("similar",direct&(data["ratio"]>=.75)),
              ("same",direct&(sp[data["x"]]==sp[data["y"]])),("twochildren",direct)):
                start = time.monotonic(),time.process_time()
                keys,edges = choose(g,data,subset,name=="twochildren")
                new,ok,joins = merge(g,keys)
                if not ok.all() or joins!=len(edges):
                    raise ValueError("Transitive change")
                yield f"{agree}_{margin}_{name}",new,keys,joins,dict(
                    wall_s=time.monotonic()-start[0],cpu_s=time.process_time()-start[1],
                    supports=int(subset.sum()),child_branches=len(edges))


def run(d,dest):
    validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"baseline"):
        pre,seq,can,phy,before = controls(d)
        src = cache(d,"R135","phy")
        g = src["groups"]
        lca = mapping(d)
        info = traits(g,d.sp,lca)
        hits = get_hits(d)
        link = cache(d,"R279","local")
        root = REC/f"results/R003-{d.name}"
        if digest(root/"trace.npz")!=read(root/"verified.json")["trace"]:
            raise ValueError("Changed lengths")
        lengths = np.load(root/"trace.npz")["lengths"]
    with timed(clock,"pivots"):
        split = (np.bincount(can)[can]!=np.bincount(phy)[phy])|((np.bincount(seq)[seq]==1)&(np.bincount(pre)[pre]>1))
        blocked = np.bincount(g[split],minlength=len(info[0]))>0
        data = anchored(g,d.sp,lca,info,src["keys"],hits,link,lengths,blocked)
        print("pivots",len(data["x"]),int(data["direct"].sum()),flush=True)
        np.savez_compressed(dest/"pivots.npz",**data)
    with timed(clock,"screen"):
        score(d,dest,src,before["phy"],policies(g,d.sp,data))
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=d.name,
          clock=clock,source=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(Dataset(sys.argv[1]),REC/"results"/sys.argv[2])
