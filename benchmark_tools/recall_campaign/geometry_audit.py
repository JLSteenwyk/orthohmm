"""R504 direct-signal envelope for geometric rescue in the real benchmark inputs."""
import os
import sys
import numpy as np

import band_probe as probe
import displaced as policy
from common import REC,digest,read,task_cpus,timed,write
from report import table
from screen_combine import cache


def phases(query,links,weak,cyclic):
    n=len(query.ids)
    order=np.argsort(links[:,0],kind="stable")
    columns=links[order,1]
    offsets=np.r_[0,np.bincount(links[:,0],minlength=n).cumsum(dtype=np.int64)]
    args=query.flat_sequences,query.offsets,query.lengths
    result=np.zeros(len(links),np.int32)
    result[order]=policy.nominate(*args,*args,columns,offsets,weak[order],cyclic)
    if np.any(result[~weak]) or np.any(result<0) or np.any(result>=query.lengths[links[:,1]]):
        raise ValueError("Invalid retry")
    return result


def restore(query,links,phase,bg,cpus):
    indices=np.flatnonzero(phase)
    values=np.full(len(links),np.inf)
    if len(indices):
        x,y=links[indices].T
        lens=query.lengths[y]
        target=policy.engine.SpeciesSequences("shift",range(len(y)),
             policy.roll(query.flat_sequences,query.offsets,query.lengths,y,phase[indices]),
             lens.cumsum(dtype=np.int64)-lens,lens)
        _,v=probe.compare(query,target,np.column_stack((x,np.arange(len(y),dtype=np.int32))),
                          bg[y],"BLOSUM62",64,cpus)
        values[indices]=v*(lens.astype(float)+1)
    return values


def summaries(groups,trial,possible,first,reachable,supported):
    if not possible and not np.all(supported<=reachable):
        raise ValueError("Impossible production hit")
    before=first.reshape(2,-1)
    after=supported.reshape(2,-1)
    if (before&~after).any():
        raise ValueError("Retained call removed")
    for endpoint,scope,ids in groups:
        a,b=before[:,ids],after[:,ids]
        yield dict(endpoint=endpoint,scope=scope,policy=trial,prefilter="bypass" if possible else "actual",
                   pairs=len(ids),old=int(a.any(axis=0).sum()),old_mutual=int(a.all(axis=0).sum()),
                   new=int(b.any(axis=0).sum()),new_mutual=int(b.all(axis=0).sum()),
                   gained=int((~a.any(axis=0)&b.any(axis=0)).sum()),
                   directions=int((b&~a).sum()))


def run(name,dest):
    probe.validate()
    dest.mkdir()
    cpus,clock=task_cpus(),{}
    with timed(clock,"mapping"):
        d=probe.Dataset(name)
        old=REC/f"results/R003-{name}"
        check=read(old/"verified.json")
        if digest(old/"trace.npz")!=check["trace"]:
            raise ValueError("Unverified trace")
        trace=dict(np.load(old/"trace.npz"))
        wide=cache(d,"R468","raw")
        _,db,sp,_=probe.prepare(name)
        x,y=probe.directions(d)
        if not all(np.array_equal(a,b) for a,b in ((x,trace["x"]),(y,trace["y"]),(sp,d.sp),
                                                   (db.lengths,trace["lengths"]),(db.ids,d.names))):
            raise ValueError("Different input")
        groups=list(probe.strata(d,x[:len(x)//2],y[:len(x)//2],cache(d,"R135","phy")))
        active=np.unique(x)
        q=probe.take([db.get_sequence(i) for i in active])
        links=np.searchsorted(active,np.column_stack((x,y))).astype(np.int32)
        sizes=np.bincount(sp,weights=db.lengths).astype(np.int64)[sp[active]]
        reachable=(trace["rank"]>0)&(trace["rank"]<=100)
    with timed(clock,"signals"):
        raw,a=probe.compare(q,q,links,sizes,"BLOSUM62",64,cpus)
        large,b=probe.compare(q,q,links,sizes,"BLOSUM62",192,cpus)
        if (not np.array_equal(raw,trace["raw"]) or not np.array_equal(a,trace["evalue"])
                or not np.array_equal(raw,wide["BLOSUM62_64"]) or not np.array_equal(large,wide["BLOSUM62_192"])
                or not np.array_equal((a<1e-4)&reachable,trace["found"]>0)):
            raise ValueError("Different scores")
        weak=a>=1e-4
        direct=phases(q,links,weak,False)
        cyclic=phases(q,links,weak,True)
        if np.any((cyclic>0)&(direct==0)):
            raise ValueError("Unexpected orientation")
        e=restore(q,links,cyclic,sizes,cpus)
    result=[]
    with timed(clock,"summaries"):
        for label,matches in (("wide",b<1e-4),("offset",(direct>0)&(2*b<1e-4)),("cyclic",e<1e-4)):
            for full in (False,True):
                admitted=np.ones(len(x),bool) if full else reachable
                result.extend(summaries(groups,label,full,(~weak)&admitted,reachable,(~weak|matches)&admitted))
    table(dest/"signals.tsv",result)
    np.savez_compressed(dest/"shifts.npz",offset=direct,cyclic=cyclic,e=e)
    write(dest/"verified.json",dict(dataset=name,job=os.environ["SLURM_JOB_ID"],clock=clock,
          code=digest(__file__),engine=digest(probe.__file__),policy=digest(policy.__file__),
          source=check["trace"],files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
