"""R632. Observable bundle costs for diagnostic upper bounds only. No inference."""
import os
import sys

import numpy as np

import tree_projection as q
from common import REC,HERE,digest,read,timed,write
from panel import rows
from reference import packed
from report import table
from scores import flatten

p,t,f,ti = q.p,q.t,q.f,q.ti
LAYERS = ("base","iter","stable",*t.NAMES)


def compact(offer,unit,tp,fp):
    if not (len(offer)==len(unit)==len(tp)==len(fp)) or any(np.any(a<0) for a in (offer,unit,tp,fp)):
        raise ValueError("Bad marginals")
    nz = (tp+fp)>0
    return dict(i=offer[nz],k=unit[nz],tp=tp[nz],fp=fp[nz])


def ob(r,z,g):
    """An incorrect member can count once in each affected RefOG."""
    u,v = z["u"],z["v"]
    size = np.bincount(g)
    parts = []
    for k,genes in r.groups.items():
        truth = np.bincount(g[list(genes)],minlength=len(size))
        outside = size-np.bincount(g[list(genes|r.excluded[k])],minlength=len(size))
        take = np.flatnonzero((u!=v) & ((truth[u]>0)|(truth[v]>0)))
        a,b = u[take],v[take]
        tp = truth[a]*truth[b]
        fp = truth[a]*outside[b]+truth[b]*outside[a]
        parts.append(compact(take,np.full_like(take,k),tp,fp))
    return {k:np.concatenate([part[k] for part in parts]) for k in parts[0]}


def busco(r,z,g):
    u,v = z["u"],z["v"]
    size = np.bincount(g[list(r.selected)],minlength=int(g.max())+1)
    total = size[u]*size[v]*(u!=v)
    positive,n = np.unique(packed(g[r.x],g[r.y],len(g)),return_counts=True)
    contact = packed(u,v,len(g))
    hit = (u!=v)&ti.contains(positive,contact)
    count = np.zeros_like(total)
    count[hit] = n[np.searchsorted(positive,contact[hit])]
    return compact(np.arange(len(u)),np.zeros(len(u),np.int64),count,total-count)


def native(r,ordered,index):
    if len(ordered)!=len(index) or np.any(np.diff(ordered)<=0):
        raise ValueError("Nonexclusive contacts within layer")
    take = r.eligible & ti.contains(ordered,r.keys)
    owners = index[np.searchsorted(ordered,r.keys[take])]
    if r.macro:
        n = len(r.families)
        label = owners.astype(np.int64)*n+r.fi[take]
        value,alln = np.unique(label,return_counts=True)
        tp = np.bincount(np.searchsorted(value,label[r.positive[take]]),minlength=len(value))
        return compact(value//n,value%n,tp,alln-tp)
    if r.name!="VGNC" or not r.positive.all():
        raise ValueError("Expected curated positives")
    fp = r.false_positives(None,pairs=ordered)
    false = np.array([a*r.n+b for a,b in fp],np.int64)
    if not ti.contains(ordered,false).all():
        raise ValueError("Unknown negative")
    hit = index[np.searchsorted(ordered,false)]
    ids,back = np.unique(np.r_[owners,hit],return_inverse=True)
    tp = np.bincount(back[:len(owners)],minlength=len(ids))
    bad = np.bincount(back[len(owners):],minlength=len(ids))
    return compact(ids,np.zeros(len(ids),np.int64),tp,bad)


def foundation(ref,before):
    raw = before.counts
    if ref.name=="Three Kingdoms":
        raw = raw.sum(axis=0,keepdims=True)
    if ref.name=="OrthoBench":
        den = [len(ref.groups[k])-1 for k in range(len(raw))]
    else:
        den = np.ones(len(raw),np.int64)
    if np.any(raw!=raw.astype(np.int64)) or np.any(np.asarray(den)<=0):
        raise ValueError("Expected integer counts")
    return dict(before=raw.astype(np.int64),den=np.asarray(den))


def reassemble(ref,before,events,keep):
    use = keep[events["i"]]
    out = before.copy()
    for i,label in enumerate(("tp","fp")):
        np.add.at(out[:,i],events["k"][use],events[label][use])
    out[:,2] -= out[:,0]-before[:,0]
    if np.any(out<0):
        raise ValueError("Double counting")
    return (*flatten(ref,out),*out.sum(axis=0))


def verify(layer,expected,z,ref,events,before,m):
    best = p.mutual(z,m)
    subset = {k:v[best] for k,v in z.items()}
    policies = p.policies if layer in LAYERS[:3] else q.policies
    checked = 0
    for name,mask in policies(subset):
        take = best.copy()
        take[best] = mask
        observed = reassemble(ref,before,events,take)
        row = expected[layer+"."+name,ref.name]
        want = tuple(float(row[s]) for s in ("precision","recall","f1","tp","fp","fn"))
        if (observed!=want or z["implied"][take].sum()!=int(row["extra_pairs"]) or
                int(row["joins"])!=int(np.count_nonzero(take & (z["u"]!=z["v"])))):
            raise ValueError(("Different projection",layer,name,ref.name,observed,want))
        checked += 1
    return checked


def run(ds,dest):
    ti.validate()
    clock,summary = {},[]
    dest.mkdir()
    with timed(clock,"input"):
        d = f.cl.Input(ds)
        m,old,g,receipt = t.checked(d)
        sources = dict(R630=receipt)
        _,sources["R628"] = p.s.prior("R628",ds)
        panel = p.s.judge(d,g,old)
        expected = {}
        for tag in ("R629","R631"):
            folder,sources[tag] = p.s.prior(tag,ds)
            for r in rows(folder/"scores.tsv"):
                expected[r["experiment"],r["endpoint"]] = r
        if len(expected)!=144*len(panel):
            raise ValueError("Missing replay target")
    for layer in LAYERS:
        with timed(clock,layer):
            z = ti.cache(d,"R628" if layer in LAYERS[:3] else "R630",layer)
            if ds=="qfo":
                add = f.expand(m,z)
                order = np.argsort(add)
                ordered = add[order]
                index = np.repeat(np.arange(len(z["u"])),z["implied"])[order]
                del add,order
            for r,before in panel:
                if r.qfo:
                    bundle = native(r,ordered,index)
                else:
                    bundle = (ob if ds=="ob" else busco)(r,z,g)
                start = foundation(r,before)
                checked = verify(layer,expected,z,r,bundle,start["before"],int(g.max())+1)
                offers,back = np.unique(bundle["i"],return_inverse=True)
                bundle["i"] = back
                tp = np.bincount(back,weights=bundle["tp"],minlength=len(offers))
                fp = np.bincount(back,weights=bundle["fp"],minlength=len(offers))
                summary.append(dict(layer=layer,endpoint=r.name,replayed=checked,
                     proposals=len(z["u"]),scoring=len(offers),tp_only=int(((tp>0)&(fp==0)).sum()),
                     mixed=int(((tp>0)&(fp>0)).sum()),fp_only=int(((tp==0)&(fp>0)).sum()),
                     raw_tp_sum=int(tp.sum()),raw_fp_sum=int(fp.sum())))
                np.savez_compressed(dest/f"{layer}_{r.name}.npz",
                          u=z["u"][offers],v=z["v"][offers],**bundle,**start)
            if ds=="qfo":
                del ordered,index
    table(dest/"events.tsv",summary)
    ti.validate()
    write(dest/"verified.json",dict(dataset=ds,job=os.environ["SLURM_JOB_ID"],
         clock=clock,code=digest(__file__),inputs=sources,
         files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
