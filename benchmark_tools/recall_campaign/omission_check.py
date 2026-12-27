"""R943. Cross-check R942 by direct omission and a reversed search of sorted sums."""
from itertools import combinations
from math import prod

import numpy as np

from common import HERE
from endpoint_tables import keyed
import joint_omissions as joint
from matched_frontiers import inputs, OURS
from panel import ENDPOINTS
from report import table
from validation_register import records


def check(x,y,field):
    if not np.isclose(x,float(y),rtol=0,atol=1.e-11):
        raise ValueError((field,x,y))


def arithmetic(e,raw,w,drop):
    # Work directly from per-unit contributions, not the matrix of
    # inclusion weights. Three Kingdoms preserves half error incidences.
    counts = raw.copy()
    if e=="OrthoBench":
        sizes = np.rint(1/w).astype(int)
        if np.any(1/sizes!=w):
            raise ValueError("OrthoBench weighting")
        counts /= sizes[:,None,None]
    elif np.any(w!=1):
        raise ValueError("Unexpected family weight")
    if e=="SwissTrees":
        t,f,m = counts.transpose(2,0,1)
        cells = np.stack([(t+2)/(t+f+4),(t+2)/(t+m+4)],axis=-1)
    else:
        cells = counts
    totals = cells.sum(axis=0)
    data = np.broadcast_to(totals,(len(drop),*totals.shape)).copy()
    for start in (1,1+len(w)):
        end = 1+len(w) if start==1 else len(drop)
        idx = np.asarray(drop[start:end])
        data[start:end] -= cells[idx].sum(axis=1)
    if e=="SwissTrees":
        divisor = np.array([len(w)-len(d) for d in drop])
        p,r = np.round(data/divisor[:,None,None],8).transpose(2,0,1)
    else:
        t,f,m = data.transpose(2,0,1)
        p,r = t/(t+f),t/(t+m)
    return np.stack([p,r,2*p*r/(p+r)],-1)


def grid():
    names,cells = joint.frames()
    masks = {}
    for k,(e,(options,axes,ranks)) in enumerate(zip(ENDPOINTS,cells,strict=True)):
        if len(options)>1:
            first,w = inputs(records("R668_units",endpoint=e),names)
            old,w2 = inputs(records("R694b_units",endpoint=e),OURS)
            idx = range(len(w))
            if w.tolist()!=w2.tolist() or options!=[()]+[(i,) for i in idx]+list(combinations(idx,2)):
                raise ValueError("Different families")
            expected = arithmetic(e,first,w,options)
            control = expected.copy()
            control[:,[names.index(i) for i in OURS]] = arithmetic(e,old,w,options)
            compare = np.stack((control,expected),axis=1)
            if not np.allclose(axes,compare,rtol=0,atol=1e-11):
                raise ValueError(("Reconstructed score drift",e))
        else:
            if e not in ("VGNC","TreeFam-A"):
                raise ValueError("Missing families")
            compare = axes
        ordered = np.sort(compare[:,:,:,2],axis=-1)[:,:,::-1]
        for i,name in enumerate(names):
            # Average ranks of every occurrence in the sorted list.
            match = ordered==compare[:,:,i,2,None]
            position = match @ np.arange(1.,11.) / match.sum(-1)
            if not np.array_equal(position,ranks[:,:,i]):
                raise ValueError(("Reconstructed ranks differ",name,e))
        cells[k] = (options,compare,ranks)
        for lim in (1,2):
            stop = sum(len(d)<=lim for d in options)
            for name in OURS:
                i = names.index(name)
                p,r,f = (compare[:stop,1,i]>=compare[:stop,0,i]).T
                masks[name,lim,e] = [stop,*[int(x.sum()) for x in (p,r,f,p&f,p&r&f)]]
    guard = keyed(records("R942_protection"),"configuration","at_most","endpoint")
    fields = ("total","precision_ok","recall_ok","f1_ok","p_f1_ok","p_r_f1_ok")
    if len(guard)!=24:
        raise ValueError("Incomplete protection census")
    for name in OURS:
        for lim in (1,2):
            masks[name,lim,"joint"] = [prod(v) for v in zip(*(masks[name,lim,e] for e in ENDPOINTS))]
    for (name,lim,e),vals in masks.items():
        if vals!=[int(guard[name,str(lim),e][k]) for k in fields]:
            raise ValueError(("Protection difference",name,lim,e))
    return names,cells


def witness(code,cells,deltas,lim):
    selected = {}
    for item in ([] if code=="none" else code.split(";")):
        ep,tail = item.split(":")
        take = tuple(int(i) for i in tail.split("+"))
        if ep in selected or ep not in ENDPOINTS or len(take)>lim:
            raise ValueError("Invalid omission")
        selected[ep] = take
    return sum(d[c[0].index(selected.get(e,()))] for e,d,c in zip(ENDPOINTS,deltas,cells,strict=True))


def compare(parts,reverse,rank):
    # Accumulate the independently reconstructed rates without rescaling.
    a,v,b,t,c = parts
    both = (a[:,None]+b[None,:]+v[0]+t[0]).ravel()
    if not reverse:
        direct = both[:,None]+c[None,:]
        if not rank and np.min(np.abs(direct))<1e-12:
            raise ValueError("Unresolved floating-point tie")
        lo = np.count_nonzero(direct<0)
        hi = np.count_nonzero(direct<=0)
    else:
        ordered = np.sort(both)
        lo = np.searchsorted(ordered,-c,side="left").sum()
        hi = np.searchsorted(ordered,-c,side="right").sum()
        if not rank and np.searchsorted(ordered,-c+1e-12).sum()!=np.searchsorted(ordered,-c-1e-12).sum():
            raise ValueError("Unresolved floating-point tie")
    return int(lo),int(hi-lo),int(len(c)*len(both)-hi)


def verify():
    names,cells = grid()
    previous = keyed(records("R695_deletions"),"configuration","other","metric","omitted_from")
    expected = keyed(records("R942_contrasts"),"configuration","other","metric","at_most")
    if len(previous)!=216 or len(expected)!=144:
        raise ValueError("Missing omission comparisons")
    for name,other,i,p,j in joint.contrasts(names):
        for metric,weights in joint.COEF.items():
            rank = metric=="mean_rank"
            axes = [c[2] if rank else c[1][:,:,:,2] for c in cells]
            terms = [(a[:,1,i]-a[:,p,j])*w for a,w in zip(axes,weights,strict=True)]
            size = sum(weights)
            obs = sum(t[0] for t in terms)
            for ep,c,d in zip(ENDPOINTS,cells,terms,strict=True):
                n = sum(len(x)==1 for x in c[0])
                if n==0:
                    continue
                prior = previous[name,other,metric,ep]
                agg = (obs+d[1:n+1]-d[0])/size
                extrema = [obs/size,agg.min(),agg.max(),np.abs(agg-obs/size).max()]
                for k,x in zip(("delta","low","high","max_abs_shift"),extrema):
                    if not np.isclose(x,float(prior[k]),rtol=0,atol=1.e-11):
                        raise ValueError(("Mismatch with R695",name,other,metric,ep,k,x,prior[k]))
                signs = [(agg>0).sum(),(agg==0).sum(),(agg<0).sum()]
                if [n,*signs]!=[int(prior[k]) for k in ("families","positive","zero","negative")]:
                    raise ValueError(("R695 signs differ",name,other,metric,ep))
            for lim in (1,2):
                row = expected[name,other,metric,str(lim)]
                reduced = [d[:sum(len(x)<=lim for x in c[0])] for d,c in zip(terms,cells)]
                check(obs/size,row["observed"],metric)
                for key,code,fun in (("minimum","argmin",min),("maximum","argmax",max)):
                    check(sum(fun(d) for d in reduced)/size,row[key],key)
                    check(witness(row[code],cells,terms,lim)/size,row[key],code)
                neg,tie,pos = compare(reduced,lim==2,rank)
                numbers = [neg+tie+pos,neg if rank else pos,tie,pos if rank else neg]
                if numbers!=[int(row[k]) for k in ("total","better","tied","worse")]:
                    raise ValueError(("Joint signs differ",row,numbers))
                yield dict(configuration=name,other=other,metric=metric,at_most=lim,
                           checked=numbers[0],strategy="direct" if lim==1 else "reversed",
                           extrema="verified",witnesses="verified",single_omissions="verified")


def run():
    table(HERE/"R943_checks.tsv",list(verify()))


if __name__=="__main__":
    run()
