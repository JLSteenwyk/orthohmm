"""R494. Estimate relative HMM score loss with disjoint native species-pair controls."""
import os
import sys

import numpy as np
import guide_quartet as design
from common import REC,digest,timed,write,task_cpus
from family_space import compact
from reference import Dataset
from report import table
from scope import composition
from screen_combine import cache
from screen_islands import controls

probe=design.probe
engine=probe.engine
secondary=probe.secondary


def pair_code(a,b,n):
    return np.minimum(a,b).astype(np.int64)*n+np.maximum(a,b)


def species_code(keys,sp):
    x,y=np.divmod(keys,len(sp))
    return pair_code(sp[x],sp[y],int(sp.max())+1)


def anchors(g,sp,lengths,native,excluded,limit=96):
    sizes,wealth,_,_=composition(g,sp)
    eligible=(sizes>=3)&(wealth==sizes)
    eligible[excluded]=False
    left,right=np.divmod(native,len(g))
    small=np.minimum(lengths[left],lengths[right])
    large=np.maximum(lengths[left],lengths[right])
    take=eligible[g[left]]&(g[left]==g[right])&(4*small>=3*large)
    keys=native[take]
    if not len(keys):
        return keys
    tag=species_code(keys,sp)
    priority=np.random.default_rng(61125).random(len(keys))
    order=np.lexsort((keys,priority,tag))
    _,first,n=np.unique(tag[order],return_counts=True,return_index=True)
    k=order[np.arange(len(keys))-np.repeat(first,n)<limit]
    return np.sort(keys[k])


def layout(prior,g,sp,lengths,native,islands,proposals):
    data={"retained":design.retained(prior,g,islands)}
    exclude=[g[islands],data["retained"]["parent"]]
    for label,item,_ in proposals:
        if label in data:
            raise ValueError("Duplicate panel")
        data[label]=dict(item)
        exclude.extend([item["a"],item["b"]])
    jobs={}
    needed=[]
    for orig,batch in ((prior,["retained"]),(g,sorted(set(data)-{"retained"}))):
        labels=np.unique(np.concatenate([data[k][p] for k in batch for p in ("a","b")]))
        rep=design.representatives(orig,sp,lengths,labels)
        slots={i:design.pairs(i,sp,rep,native) for i in labels}
        for label in batch:
            item=data[label]
            for field in ("links","observed","internal_a","internal_b"):
                item[field]=np.zeros(len(item["a"]),np.int64)
            for field in ("excess_fast","excess_shrink"):
                item[field]=np.full(len(item["a"]),np.nan)
            for pos,(a,b) in enumerate(zip(item["a"],item["b"],strict=True)):
                x,u=slots[a]
                y,v=slots[b]
                key=tuple(x),tuple(y)
                if key not in jobs:
                    if len(np.unique(sp[np.r_[x,y]]))!=len(x)+len(y):
                        raise ValueError("Overlapping source species")
                    within_a=pair_code(x[u[:,0]],x[u[:,1]],len(g))
                    within_b=pair_code(y[v[:,0]],y[v[:,1]],len(g))
                    crossing=pair_code(x[:,None],y[None,:],len(g)).ravel()
                    jobs[key]=(within_a,within_b,crossing,[])
                    needed.extend((within_a,within_b,crossing))
                jobs[key][-1].append((label,pos))
    standard=anchors(g,sp,lengths,native,np.unique(np.concatenate(exclude)))
    wanted=np.unique(np.concatenate([standard,*needed]))
    if len(wanted)>10000000 or np.any(np.isin(g[standard//len(g)],np.concatenate(exclude))):
        raise ValueError("Invalid controls or exceeded budget")
    return data,jobs,wanted,standard


def self_scores(db,sp,active,cpu):
    lengths=db.lengths[active]
    flat=secondary._gather(db.flat_sequences,db.offsets[active],lengths)
    packed=secondary.SpeciesSequences("self",range(len(active)),flat,
                                     np.cumsum(lengths,dtype=np.int64)-lengths,lengths)
    target_size=np.bincount(sp,weights=db.lengths).astype(np.int64)[sp[active]]
    matrix="BLOSUM62"
    q=np.arange(len(active),dtype=np.int32)
    result=engine._score_candidates(packed,packed,q,np.arange(len(active)+1,dtype=np.int64),
                engine.get_matrix(matrix),engine.get_background_freqs(matrix),*engine.get_ka_params(matrix),
                64,cpu,use_gpu=False,database_sizes=target_size)
    if (not np.array_equal(q,result.query_indices) or not np.array_equal(q,result.target_indices)
            or not np.isfinite(result.scores).all()):
        raise ValueError("Unexpected self scores")
    out=np.full(len(sp),np.nan)
    out[active]=result.scores
    return out


def deficit(a,b,aa,bb):
    valid=(a>0)&(b>0)&(aa>0)&(bb>0)
    output=np.full(len(a),np.nan)
    output[valid]=np.maximum(0,.5*(np.log(aa[valid])+np.log(bb[valid])-
                                    np.log(a[valid])-np.log(b[valid])))
    return output


def relative(keys,sp,background,loss,min_n=8):
    index=species_code(keys,sp)
    pos=np.searchsorted(keys,background)
    if not np.array_equal(keys[pos],background):
        raise ValueError("Missing anchors")
    pos=pos[np.isfinite(loss[pos])]
    pos=pos[np.argsort(index[pos],kind="stable")]
    labels,starts,counts=np.unique(index[pos],return_index=True,return_counts=True)
    rate=np.full((int(sp.max())+1)**2,np.nan)
    for label,start,n in zip(labels,starts,counts,strict=True):
        if n>=min_n:
            rate[label]=np.median(loss[pos[start:start+n]])
    return (loss+.02)/(rate[index]+.02),int(np.isfinite(rate).sum())


def normalized(db,sp,wanted,standard,cpu):
    if not len(wanted):
        return np.array([],float),0,dict(keys=wanted)
    both=probe.rescore(db,sp,wanted,cpu)
    x,y=np.divmod(wanted,len(sp))
    selfs=self_scores(db,sp,np.unique(np.r_[x,y]),cpu)
    forward,backward=[both["score"][np.searchsorted(both["keys"],k)].astype(float)
                      for k in (wanted,y*len(sp)+x)]
    losses=deficit(forward,backward,selfs[x],selfs[y])
    ratio,n=relative(wanted,sp,standard,losses)
    return ratio,n,both


def compare(a,b,c):
    inside=[]
    for rates in (a,b):
        if len(rates):
            inside.append(np.median(rates))
    if not inside or not len(c):
        return np.nan,np.nan
    across=np.median(c)
    prior=np.exp(np.log(inside).sum()/(len(inside)+1))
    return across/max(inside),across/prior


def populate(data,jobs,wanted,rates):
    def available(k):
        values=rates[np.searchsorted(wanted,k)]
        return values[np.isfinite(values)]
    for u,v,c,where in jobs.values():
        a,b,cross=map(available,(u,v,c))
        fast,shrink=compare(a,b,cross) if 2*len(cross)>=len(c) else (np.nan,np.nan)
        for label,idx in where:
            item=data[label]
            item["links"][idx]=len(c)
            item["observed"][idx]=len(cross)
            item["internal_a"][idx]=len(a)
            item["internal_b"][idx]=len(b)
            item["excess_fast"][idx]=fast
            item["excess_shrink"][idx]=shrink


def totals(data):
    for key,v in data.items():
        valid=np.isfinite(v["excess_fast"])
        if np.any(v["observed"]>v["links"]) or not np.array_equal(valid,np.isfinite(v["excess_shrink"])):
            raise ValueError("Invalid coverage")
        yield dict(panel=key,edges=len(valid),usable=int(valid.sum()),
               no_internal=int(((v["internal_a"]+v["internal_b"])==0).sum()),
               thin_cross=int((2*v["observed"]<v["links"]).sum()),
               fast_above=int((v["excess_fast"]>1.5).sum()),
               shrink_above=int((v["excess_shrink"]>1.5).sum()))


def run(name,dest):
    probe.validate()
    dest.mkdir()
    clock={}
    with timed(clock,"inputs"):
        d=Dataset(name)
        prior=controls(d)[3]
        _,db,sp,_=probe.prepare(name)
        if not np.array_equal(d.sp,sp) or list(d.ids)!=list(db.ids):
            raise ValueError("Input order mismatch")
        arm=cache(d,"R135","phy")
        g=compact(arm["groups"])
        proposals=list(probe.proposals(g,sp,cache(d,"R186","phy")))
    with timed(clock,"anchors"):
        data,jobs,wanted,standard=layout(prior,g,sp,db.lengths,arm["keys"],arm["islands"],proposals)
        print(len(standard),len(wanted),flush=True)
    with timed(clock,"scores"):
        rates,k,both=normalized(db,sp,wanted,standard,task_cpus())
        check=cache(d,"R190","evidence")
        overlap,i,j=np.intersect1d(both["keys"],check["keys"],return_indices=True)
        if not len(overlap) or not all(np.array_equal(both[y][i],check[y][j]) for y in ("score","evalue")):
            raise ValueError("Inconsistent scores")
    with timed(clock,"excess"):
        populate(data,jobs,wanted,rates)
        table(dest/"support.tsv",list(totals(data)))
        np.savez_compressed(dest/"details.npz",**{label+"_"+k:v for label,item in data.items() for k,v in item.items()})
    write(dest/"verified.json",dict(dataset=name,job=os.environ["SLURM_JOB_ID"],clock=clock,
          code=digest(__file__),kernel=digest(probe.__file__),anchors=len(standard),usable_species_pairs=k,
          comparisons=len(wanted),overlap=len(overlap),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
