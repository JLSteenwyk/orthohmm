"""R318. Count pre-split reciprocal tracks, not repeated observations within a sister clade."""
import os
import sys
import numpy as np
from numba import njit

from teacher_data import Input,Leaders,validate,cache,mapping
from common import HERE,REC,digest,timed,write
from reference import contains,Dataset,packed
from scores import Outcome
from report import table
from backbone import rec,backbone
from panel import rows

SOURCES = ("native","inside","free")
FIELDS = ("same","opposition","full")


@njit(cache=True)
def tracks(sp,h):
    """Unique reciprocals and margins, aligned with sparse query rows."""
    gap = np.zeros(len(h.target),np.float32)
    for a in range(len(sp)):
        for i in range(h.offsets[a],h.offsets[a+1]):
            b = h.target[i]
            if sp[a]==sp[b] or h.score[i]<=h.runner_up[i]:
                continue
            j = rec._find(sp,h,b,sp[a])
            if j>=0 and h.target[j]==a and h.score[j]>h.runner_up[j]:
                gap[i] = 1.-max(h.runner_up[i]/h.score[i],h.runner_up[j]/h.score[j])
    return gap


@njit(cache=True)
def alternate(sp,h,gap,u,t):
    j = rec._find(sp,h,u,t)
    return gap[j] if j>=0 else 0.


@njit(cache=True)
def observed(keys,sp,lca,h,gap):
    # Each outgroup species outside LCA(a,b) attaches at exactly one
    # ancestral node. Each node contributes at most one vote per channel.
    out = np.zeros((len(keys),2,3),np.int16)
    seen = np.full((len(lca),2,3),-1,np.int64)
    for k,key in enumerate(keys):
        a,b = key//len(sp),key%len(sp)
        x,y = sp[a],sp[b]
        node = lca[x,y]
        i,j = h.offsets[a],h.offsets[b]
        stop,end = h.offsets[a+1],h.offsets[b+1]
        while i<stop and j<end:
            u,v = h.target[i],h.target[j]
            t,s = sp[u],sp[v]
            if t<s:
                i+=1
                continue
            if t>s:
                j+=1
                continue
            level = min(gap[i],gap[j])
            i+=1
            j+=1
            anchor = lca[node,t]
            if level<=0 or node==anchor:
                continue
            one,both = 0.,0.
            if u!=v:
                # a<->u, b<->v; also test u<->b' and v<->a'.
                # A unique partner cannot be b (a) because b (a) chose v (u).
                left = alternate(sp,h,gap,u,y)
                right = alternate(sp,h,gap,v,x)
                one,both = min(level,max(left,right)),min(level,min(left,right))
            for z,strength in enumerate((level if u==v else 0.,one,both)):
                if strength<=0:
                    continue
                for kind in range(1+int(strength>=.05)):
                    if seen[anchor,kind,z]!=k:
                        seen[anchor,kind,z] = k
                        out[k,kind,z]+=1
    return out


def opportunity(sp,h,g,pre,prior):
    if len(g)!=len(sp) or len(pre)!=len(g) or len(prior)==0 or np.any(np.diff(prior)<=0):
        raise ValueError("Bad input")
    if np.any(sp[prior//len(g)]==sp[prior%len(g)]):
        raise ValueError("Within-species call")
    for same,where in ((True,g),(False,pre)):
        i,j,delta = backbone(where,sp,h)
        select = delta>0
        if not same:
            free = np.bincount(g)[g]==1
            select &= free[i]&free[j]
        keys = np.sort(packed(i[select],j[select],len(g)))
        if np.any(np.diff(keys)<=0):
            raise ValueError("Repeated offer")
        yield keys[~contains(prior,keys)]


def propose(sp,lca,h,g,pre,prior):
    if (sp.min()<0 or sp.max()>=32767 or sp.max()>=len(lca)
            or not np.array_equal(lca,lca.T)):
        raise ValueError("Invalid species table")
    inside,free = opportunity(sp,h,g,pre,prior)
    gap = tracks(sp,h)
    keys = np.concatenate([prior,inside,free])
    counts = observed(keys,sp,lca,h,gap)
    if (np.any(counts[:,1]>counts[:,0]) or np.any(counts[:,:,2]>counts[:,:,1])):
        raise ValueError("Non-nested evidence")
    return dict(keys=keys,boundaries=np.cumsum([0,len(prior),len(inside),len(free)]),counts=counts)


def chunks(z):
    for i,scope in enumerate(SOURCES):
        start,end = z["boundaries"][i:i+2]
        yield scope,z["keys"][start:end],z["counts"][start:end]


def alignment(r,keys):
    selected = Outcome(r,pairs=keys)
    if r.macro:
        wrong = r.keys[list(selected.fp)]
    else:
        wrong = np.array([a*r.n+b for a,b in selected.fp],np.int64)
    good = r.keys[selected.tp]
    def locate(ids):
        i = np.searchsorted(keys,ids)
        if len(i) and (i.max()>=len(keys) or np.any(keys[i]!=ids)):
            raise ValueError("Not observed")
        return i
    return locate(good),locate(wrong),selected


def available(d,z):
    truth = {r["endpoint"]:r for r in rows(HERE/"R135_scores.tsv")
             if r["dataset"]==d.name and r["mode"]=="phy"}
    for name,keys,count in chunks(z):
        for r in d.refs:
            tp,fp,selected = alignment(r,keys)
            if name=="native" and any(selected.summary[k]!=int(truth[r.name][k]) for k in ("tp","fp","fn")):
                raise ValueError("R135 mismatch")
            for mode,index in (("unique",0),("strong",1)):
                same,opp,full = count[:,index,:].T
                supported = (same>0)&(opp==0)
                opposed = (same==0)&(opp>0)
                for case,use in (("all",np.ones(len(keys),bool)),("consistent",supported),
                                 ("repeated",supported&(same>=2)),("contradicted",opposed),
                                 ("double",opposed&(full>0)),("repeated_double",opposed&(full>=2)),
                                 ("mixed",(same>0)&(opp>0)),("none",(same==0)&(opp==0))):
                    n1,n0 = int(use[tp].sum()),int(use[fp].sum())
                    yield dict(scope=name,margin=mode,evidence=case,endpoint=r.name,keys=int(use.sum()),
                           tp=n1,fp=n0,annotated_ratio=n1/(n1+n0) if n1+n0 else None)


def run(dataset,dest):
    validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"input"):
        d = Input(dataset)
        tree = mapping(d)
        c = cache(d,"R135","phy")
        p = cache(d,"R201","prior")
        h = Leaders(*(p[k] for k in ("offset","target","score","runner")))
    with timed(clock,"infer"):
        z = propose(d.sp,tree,h,c["groups"],d.pre,c["keys"])
        np.savez_compressed(dest/"tracks.npz",**z)
    with timed(clock,"audit"):
        table(dest/"opportunity.tsv",list(available(Dataset(dataset),z)))
    write(dest/"verified.json",dict(dataset=dataset,job=os.environ["SLURM_JOB_ID"],clock=clock,
          code=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
