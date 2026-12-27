"""R843. Evaluate complete tie blocks only; not a deployable scoring function."""
from math import lcm
import os
import shutil
import sys

import numpy as np

import direct_contacts as dc
from common import HERE,REC,digest,task_cpus,write
from limit_check import scores
from panel import ENDPOINTS,prf
from report import table
from validation_register import records, check, M


def fixed(ep):
    items = sorted(records("R839_units",mode="phy",endpoint=ep),key=lambda r:int(r["index"]))
    return [tuple(int(r[k]) for k in ("tp","fp","fn","divisor")) for r in items]


def stored(ep):
    ticket, = records("R668_scores",configuration="OrthoHMM2-Phy",endpoint=ep,arm="recovery")
    return ticket["dataset"],[float(ticket[k]) for k in M]


def blocks(value):
    if value.ndim!=1 or np.any(value<0) or not np.all(np.isfinite(value)):
        raise ValueError("Corrupt ordering")
    ix = np.argsort(-value,kind="stable")
    ix = ix[value[ix]>0]
    if not len(ix):
        return ix,np.array([0]),np.array([np.inf])
    score = value[ix]
    start = np.r_[0,np.flatnonzero(np.diff(score))+1]
    return ix,np.r_[start,len(ix)],np.r_[np.inf,score[start]]


def unsmoothed(base,index,truth,ends):
    # Common denominator avoids both floating precision guards and integer overflow.
    denom = lcm(*(r[3] for r in base))
    weights = [denom//r[3] for r in base]
    tp,fp,n = (sum(r[j]*w for w,r in zip(weights,base,strict=True)) for j in range(3))
    a,b = tp,fp
    prev = 0
    family,positive = index.tolist(),truth.tolist()
    for end in ends:
        for k in range(prev,end):
            if positive[k]:
                a += weights[family[k]]
            else:
                b += weights[family[k]]
        yield (*prf(a/(a+b),a/(tp+n)),a*fp>=tp*b)
        prev = end


def smoothed(ep,base,index,truth,ends):
    counts = [list(row) for row in base]
    reference = scores(ep,base)[0]
    previous = 0
    for stop in ends:
        for k in range(previous,stop):
            u = counts[index[k]]
            if truth[k]:
                u[0] += 1
                u[2] -= 1
            else:
                u[1] += 1
        p,r,f = scores(ep,counts)
        yield (p,r,f,p>=reference)
        previous = stop


def profile(ep,d,base):
    index,ends,cuts = blocks(d["score"])
    args = base,d["unit"][index],d["truth"][index],ends
    result = smoothed(ep,*args) if ep in ("SwissTrees","TreeFam-A") else unsmoothed(*args)
    p,r,f,ok = np.array(list(result)).T
    if len(cuts)!=len(f) or np.any(np.diff(r)<0) or not ok[0] or not np.all(np.diff(cuts)<0):
        raise ValueError("Nonmonotone prefix")
    return dict(cut=cuts,end=ends,precision=p,recall=r,f1=f,eligible=ok.astype(bool))


def choose(f1,allowed):
    if not allowed[0] or not np.isfinite(f1).all() or len(allowed)!=len(f1):
        raise ValueError("No unaltered baseline")
    return {"open":int(f1.argmax()),"guarded":int(np.where(allowed,f1,-1.).argmax())}


def selections(profiles):
    # Merge descending distinct scores. Include unchanged endpoints at +inf
    # and all ties on all endpoints at a shared threshold.
    cuts = -np.unique(-np.concatenate([v["cut"] for v in profiles.values()]))
    locations = {ep:np.searchsorted(-z["cut"],-cuts,side="right")-1 for ep,z in profiles.items()}
    f = np.mean([profiles[ep]["f1"][i] for ep,i in locations.items()],axis=0)
    ok = np.all([profiles[ep]["eligible"][i] for ep,i in locations.items()],axis=0)
    shared = choose(f,ok)
    for ep,p in profiles.items():
        for label,ix in dict(all=len(p["cut"])-1,**choose(p["f1"],p["eligible"])).items():
            yield ep,"local",label,ix,p["cut"][ix],len(p["cut"]),int(p["eligible"].sum())
        for label,i in shared.items():
            yield ep,"common",label,int(locations[ep][i]),cuts[i],len(cuts),int(ok.sum())


def recount(ep,d,counts,p,ix,cut):
    mask = (d["score"]>0)&(d["score"]>=cut)
    if mask.sum()!=p["end"][ix]:
        raise ValueError("Split tie")
    n = len(counts)
    good,bad = (np.bincount(d["unit"][mask&(d["truth"]==v)],minlength=n) for v in (True,False))
    after = [(t+x,f+y,m-x,w) for (t,f,m,w),x,y in zip(counts,good.tolist(),bad.tolist(),strict=True)]
    rates = scores(ep,after)
    for metric,x in zip(M,rates,strict=True):
        check(x,p[metric][ix],metric)
    units = [dict(index=j,tp_added=int(a),fp_added=int(b)) for j,(a,b) in
             enumerate(zip(good,bad,strict=True)) if a+b]
    stats = dict(tp_added=int(good.sum()),fp_added=int(bad.sum()),eligible=int(p["eligible"][ix]),
                 **dict(zip(M,rates,strict=True)),delta_f1=rates[2]-p["f1"][0])
    return stats,units


def study(data,dest):
    choice,changes,events = [],[],[]
    base = {ep:fixed(ep) for ep in ENDPOINTS}
    for source in ("whole","outside"):
        for order in dc.ORDERS:
            profiles,selected = {},{}
            for ep,d in data.items():
                mask = d["outside"] if source=="outside" else np.ones(len(d["unit"]),bool)
                z = selected[ep] = dict(unit=d["unit"][mask],truth=d["truth"][mask],score=d[order][mask])
                p = profiles[ep] = profile(ep,z,base[ep])
                for key,v in zip(M,stored(ep)[1],strict=True):
                    check(v,p[key][0],key)
                np.savez_compressed(dest/(ep+"_"+source+"_"+order+".npz"),**p)
            for ep,scope,kind,i,cut,n,valid in selections(profiles):
                key = dict(endpoint=ep,source=source,order=order,scope=scope,choice=kind)
                events.append(dict(**key,threshold=float(cut) if np.isfinite(cut) else None))
                stats,units = recount(ep,selected[ep],base[ep],profiles[ep],i,cut)
                choice.append(dict(**key,prefix=i,trials=n,admissible=valid,**stats))
                changes.extend(dict(**key,**r) for r in units)
            print(source,order,len(choice),flush=True)
    table(dest/"choice.tsv",choice)
    table(dest/"units.tsv",changes)
    table(dest/"thresholds.tsv",events)


def run(label):
    if label.split("-")[1]!="all" or task_cpus()!=1 or shutil.disk_usage(REC).free<220*2**30:
        raise ValueError("Unexpected settings")
    dest = REC/"results"/label
    dest.mkdir()
    data,bindings = {},{}
    for ep in ENDPOINTS:
        ds = stored(ep)[0]
        root,doc,bindings[ds] = dc.design.verified("R842",ds)
        if doc["script"]!=digest(dc.__file__):
            raise ValueError("Changed scoring code")
        with np.load(root/(ep+".npz")) as archive:
            data[ep] = dict(archive)
    study(data,dest)
    write(dest/"verified.json",dict(dataset="all",job=os.environ["SLURM_JOB_ID"],script=digest(__file__),
        inputs=bindings,design=digest(HERE/"DIRECT_LIMITS.md"),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1])
