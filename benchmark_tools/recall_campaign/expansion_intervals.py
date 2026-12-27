"""R759. Joint, retrospective family contrasts, conditional on selected methods."""
import numpy as np

from common import HERE
from expansion_summary import A,B,C,D,CROSS,M,SEQ,JOIN,RS,RP,item
from matched_frontiers import ratio,score
from report import table
from validation_register import records,check


ENDPOINTS = dict(ob="OrthoBench",three="Three Kingdoms",qfo="SwissTrees",ygob="YGOB")
NATIVE = dict(S=SEQ,J=JOIN,A=A,B=B,C=C,D=D,RS=RS,RP=RP)
ROOT = dict(zip("abcd",CROSS,strict=True))
EXTERNAL = dict(OS="OrthoFinder-Seq",OP="OrthoFinder-Phy")
PILLARS = dict(OS="orthofinder_sequence_only",OP="orthofinder_full")
LABELS = (*NATIVE,*ROOT,*EXTERNAL)
DRAWS = 100000
SEED = 61130


def effects(x):
    # For the four lowercase terms, apply the same pair-at-root restriction
    # and no satellite detachments, regardless of original/expanded families.
    native = x["D"]-x["J"]
    before = x["A"]-x["S"]
    yield "reconcile_original", before
    yield "reconcile_expanded", native
    yield "expansion_reconciliation_interaction", native-before
    yield "provisional_expansion", x["J"]-x["S"]
    yield "expansion", x["D"]-x["A"]
    yield "recovery_phy", x["RP"]-x["D"]
    yield "recovery_seq", x["RS"]-x["S"]
    yield "mode_recovery", x["RP"]-x["RS"]
    yield "phy_vs_orthofinder", x["RP"]-x["OP"]
    yield "seq_vs_orthofinder", x["RS"]-x["OS"]
    for title,keys in (("native_","ABCD"),("matched_","abcd")):
        a,b,c,d = [x[k] for k in keys]
        yield title+"family", ((c-a)+(d-b))/2
        yield title+"guide", ((b-a)+(d-c))/2
    yield "root_filter", x["a"]-x["A"]
    yield "satellite", x["D"]-x["d"]


def contract(counts,w):
    """Coalesce identical count vectors. Paired draws retain their multiplicities."""
    n,m,k = counts.shape
    if (m!=len(LABELS) or k!=3 or w.shape!=(n,) or n<2 or
            np.any(~np.isfinite(counts)) or np.any(counts<0) or np.any(2*counts%1)
            or not np.isfinite(w).all() or np.any(w<=0)):
        raise ValueError("Invalid count table")
    truth = counts[:,:,0]+counts[:,:,2]
    if np.any(truth!=truth[:,:1]) or np.any(truth%1) or not truth.sum():
        raise ValueError("Unpaired reference")
    data = np.column_stack([w,truth[:,0],counts[:,:,:2].reshape(n,-1)])
    names = ["weight","truth"]+[k+"_"+metric for k in LABELS for metric in ("tp","fp")]
    values,freq = np.unique(data,axis=0,return_counts=True)
    for row,r in zip(values,freq,strict=True):
        yield dict(freq=r,**{k:int(v) if v.is_integer() else v for k,v in zip(names,row,strict=True)})


def expand(entries):
    freq = np.array([int(v["freq"]) for v in entries])
    w = np.array([float(v["weight"]) for v in entries])
    counts = np.array([[[float(r[k+"_tp"]),float(r[k+"_fp"]),float(r["truth"])-float(r[k+"_tp"])]
                        for k in LABELS] for r in entries])
    canonical = list(contract(counts,w))
    if len(canonical)!=len(entries) or np.any(freq<1):
        raise ValueError("Duplicate or empty strata")
    for i,row in enumerate(canonical):
        if any(float(entries[i][k])!=v for k,v in row.items() if k!="freq"):
            raise ValueError("Noncanonical order")
    return counts,w,freq


def measures(endpoint,counts,w,sample):
    if endpoint=="SwissTrees":
        # The number of drawn reference families is not the number of
        # unique sufficient statistics after lossless compression.
        t,f,m = np.moveaxis(counts,-1,0)
        n = sample.sum(axis=1,keepdims=True)
        return ratio((sample@((t+2)/(t+f+4)))/n,(sample@((t+2)/(t+m+4)))/n)
    if endpoint not in ENDPOINTS.values():
        raise ValueError("Not a family-resolved endpoint")
    label = "Three Kingdoms" if endpoint=="YGOB" else endpoint
    return score(label,counts,w,sample)


def published(ds,ep,key):
    if key in NATIVE:
        cell = NATIVE[key]
        source = "R665_cells" if cell in CROSS else "R662_cells"
        row = item(ds,source,cell=cell,endpoint=ep)
    elif key in ROOT:
        row = item(ds,"R756_scores",cell=ROOT[key],layer="root_only",endpoint=ep)
    elif ds=="ygob":
        return [float(item(ds,"R180_comparisons",comparison=PILLARS[key],candidate="recovery_phy",
                           metric=m)["comparator_score"]) for m in M]
    else:
        row = item(ds,"R668_scores",configuration=EXTERNAL[key],endpoint=ep)
    return [float(row[m]) for m in M]


def verify(ds,ep,point):
    reported = np.array([published(ds,ep,k) for k in LABELS])
    if ep=="SwissTrees":
        point = ratio(np.round(point[:,0],8),np.round(point[:,1],8))
    if not np.allclose(point,reported,rtol=0,atol=1e-11):
        raise ValueError(("Policy panel differs",ep,np.max(np.abs(point-reported),axis=1)))
    observed = dict(effects(dict(zip(LABELS,reported,strict=True))))
    for i,k in enumerate(M):
        record = item(ds,"R757_effects",endpoint=ep,metric=k)
        for key in ("family","guide","native_family","native_guide","root_filter","satellite","joint"):
            contrast = {"family":"matched_family","guide":"matched_guide","joint":"expansion"}.get(key,key)
            check(record[key],observed[contrast][i],key)
    return observed


def intervals(ep,counts,w,freq,observed,draws=DRAWS):
    n = int(freq.sum())
    rng = np.random.Generator(np.random.PCG64(SEED))
    samples = np.empty((draws,len(LABELS),3))
    for start in range(0,draws,250):
        size = min(250,draws-start)
        sample = rng.multinomial(n,freq/n,size=size)
        samples[start:start+size] = measures(ep,counts,w,sample)
    if not np.isfinite(samples).all():
        raise ValueError("Non-finite resample")
    contrasts = len(observed)*len(M)
    if contrasts!=48:
        raise ValueError("Panel changed")
    axes = dict(zip(LABELS,np.moveaxis(samples,1,0),strict=True))
    tail = .025/contrasts
    for name,delta in effects(axes):
        lo,a,b,hi = np.quantile(delta,[tail,.025,.975,1-tail],axis=0)
        for i,m in enumerate(M):
            yield dict(endpoint=ep,contrast=name,metric=m,families=n,profiles=len(freq),draws=draws,
                       seed=SEED,contrasts=contrasts,delta=observed[name][i],
                       low=a[i],high=b[i],low_adjusted=lo[i],high_adjusted=hi[i])


def study(ds,ep):
    source = records("R758_units",dataset=ds,endpoint=ep)
    counts,w,freq = expand(source)
    meta = item(ds,"R758_proof",endpoint=ep)
    if (freq.sum()!=int(meta["families"]) or len(freq)!=int(meta["profiles"])
            or (ep!="OrthoBench" and (w!=1).any())):
        raise ValueError("Family profile changed")
    point = measures(ep,counts,w,freq[None,:])[0]
    observed = verify(ds,ep,point)
    yield from intervals(ep,counts,w,freq,observed)


def run():
    results = [dict(dataset=ds,**r) for ds,ep in ENDPOINTS.items() for r in study(ds,ep)]
    table(HERE/"R759_intervals.tsv",results)


if __name__=="__main__":
    run()
