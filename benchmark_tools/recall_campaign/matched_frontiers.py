"""R669: conditional joint family resampling, never resampling individual pairs."""
import numpy as np

from common import HERE
from panel import rows
from report import table


ENDPOINTS = ("OrthoBench","SwissTrees","Three Kingdoms")
METRICS = ("precision","recall","f1")
OURS = ("OrthoHMM2-Seq","OrthoHMM2-Phy")


def ratio(p,r):
    f = np.divide(2*p*r,p+r,out=np.zeros_like(p),where=(p+r)>0)
    return np.stack([p,r,f],axis=-1)


def score(endpoint,counts,weights,sample):
    """counts: family x method x [tp,fp,fn]. sample: draw x family."""
    if endpoint not in ENDPOINTS:
        raise ValueError("No family interval on this endpoint")
    tp,fp,fn = np.moveaxis(counts,-1,0)
    if endpoint=="SwissTrees":
        return ratio(sample@((tp+2)/(tp+fp+4))/counts.shape[0],
                     sample@((tp+2)/(tp+fn+4))/counts.shape[0])
    weighted = sample*weights
    t, f, m = (weighted@x for x in (tp,fp,fn))
    p = np.divide(t,t+f,out=np.zeros_like(t),where=t+f>0)
    return ratio(p,t/(t+m))


def events(axes):
    if not np.isfinite(axes).all() or axes.min()<0 or axes.max()>1:
        raise ValueError("Invalid measures")
    p,r,f = np.moveaxis(axes,-1,0)
    # For each method j, is there an i that equals or improves both
    # axes and improves at least one? Exact ties stay on the frontier.
    weak = (p[:,:,None]>=p[:,None,:]) & (r[:,:,None]>=r[:,None,:])
    strict = (p[:,:,None]>p[:,None,:]) | (r[:,:,None]>r[:,None,:])
    frontier = ~np.any(weak & strict,axis=1)
    wins = np.sum(f[:,:,None]>f[:,None,:],axis=1)
    ties = np.sum(f[:,:,None]==f[:,None,:],axis=1)
    return frontier,1+wins+(ties-1)/2,wins==0


def inputs(items,methods):
    index = {(int(r["index"]),r["configuration"]):r for r in items}
    n,rem = divmod(len(items),len(methods))
    if n<2 or rem or len(index)!=len(items) or set(index)!={(i,k) for i in range(n) for k in methods}:
        raise ValueError("Unbalanced family data")
    data = np.array([[[float(index[i,k][f]) for f in ("tp","fp","fn","weight")]
                      for k in methods] for i in range(n)])
    tt = data[:,:,0]+data[:,:,2]
    w = data[:,:,3]
    if (not np.isfinite(data).all() or data.min()<0 or w.min()<=0 or np.any(tt!=tt[:,0,None])
            or np.any(w!=w[:,0,None]) or tt.min()<=0):
        raise ValueError("Mismatched family controls")
    return data[:,:,:3].copy(),w[:,0].copy()


def resample(e,counts,w,draws=20000):
    rng = np.random.default_rng(61125)
    n = len(w)
    data = []
    for start in range(0,draws,500):
        sample = rng.multinomial(n,np.full(n,1/n),size=min(draws-start,500))
        data.append(score(e,counts,w,sample))
    return np.concatenate(data)


def analyze(e,units,reported,old):
    panel = {r["method"]:r for r in reported if r["panel"]=="R135" and r["endpoint"]==e}
    methods = sorted(panel)
    if len(panel)!=10 or not set(OURS)<=panel.keys():
        raise ValueError("Unexpected comparator count")
    counts,w = inputs([r for r in units if r["endpoint"]==e],methods)
    point = score(e,counts,w,np.ones((1,len(w))))[0]
    target = np.array([[float(panel[k][f]) for f in METRICS] for k in methods])
    if e=="SwissTrees":
        point = ratio(np.round(point[:,0],8),np.round(point[:,1],8))
    if not np.allclose(point,target,rtol=0,atol=1e-11):
        raise ValueError(("Reconstructed scores differ",e,(point-target).max()))
    samples = resample(e,counts,w)
    # Intervals use the existing unrounded macro estimator (R330).
    # Apply the reporting convention to frontier and rank decisions.
    published = (ratio(np.round(samples[:,:,0],8),np.round(samples[:,:,1],8))
                 if e=="SwissTrees" else samples)
    member, rank, best = events(published)
    obs,r0,_ = events(target[None,:,:])
    freq, delta = [],[]
    for i,k in enumerate(methods):
        if str(obs[0,i])!=panel[k]["frontier"] or r0[0,i]!=float(panel[k]["rank"]):
            raise ValueError("Dominance or rank disagreement")
        lo,mid,hi = np.quantile(rank[:,i],[.025,.5,.975])
        freq.append(dict(endpoint=e,configuration=k,families=len(w),draws=len(samples),
            frontier=bool(obs[0,i]),frontier_fraction=member[:,i].mean(),best_or_tied_fraction=best[:,i].mean(),
            observed_rank=r0[0,i],rank_low=lo,rank_median=mid,rank_high=hi))
        if k not in OURS:
            continue
        for j,rival in enumerate(methods):
            if rival in OURS:
                continue
            for a,f in enumerate(METRICS):
                diff = samples[:,i,a]-samples[:,j,a]
                low,high = np.quantile(diff,[.025,.975])
                obs_diff = target[i,a]-target[j,a]
                if rival==k.replace("OrthoHMM2-","OrthoFinder-"):
                    rev = old[e,k.split("-")[-1].lower(),f]
                    if not np.allclose([float(rev[q]) for q in ("d_full","low","high")],
                                       [obs_diff,low,high],rtol=0,atol=1e-11):
                        raise ValueError(("Inconsistent with R330",e,k,f))
                delta.append(dict(endpoint=e,configuration=k,other=rival,metric=f,delta=obs_diff,
                                  low=low,high=high))
    return freq,delta


def run():
    units = list(rows(HERE/"R668_units.tsv"))
    ref = list(rows(HERE/"R273b_points.tsv"))
    prev = {(r["endpoint"],r["mode"],r["metric"]):r for r in rows(HERE/"R330_uncertainty.tsv")}
    if {r["endpoint"] for r in units}!=set(ENDPOINTS):
        raise ValueError("Unexpected endpoint list")
    freq,delta = [],[]
    for e in ENDPOINTS:
        a,b = analyze(e,units,ref,prev)
        freq.extend(a)
        delta.extend(b)
    table(HERE/"R669_frequency.tsv",freq)
    table(HERE/"R669_deltas.tsv",delta)


if __name__=="__main__":
    run()
