"""R015: isolate contributions from actual new alignments, trees and reconciliation."""
import argparse
import os
import resource
import time

import numpy as np

from common import REC, digest, read, timed, write
from reference import Dataset
from report import table
from scores import Outcome
from scope import composition
from screen_islands import controls
from stages import checked


def validated(path):
    manifest = read(path/"verified.json")
    if digest(path/"calls.npz")!=manifest["files"]["calls.npz"]:
        raise ValueError("Tree product hash mismatch")
    return dict(np.load(path/"calls.npz"))


def dimensions(d, pre, candidate, calls):
    f = calls["family"]+1
    use=f>0
    s,p,m,_=composition(f,d.sp)
    if np.any(np.bincount(candidate)[candidate[use]]!=1):
        raise ValueError("Not isolated")
    own=np.zeros_like(s)
    own[f]=pre
    if not np.all(own[f[use]]==pre[use]):
        raise ValueError("Cross-cluster inputs")
    complete=s==np.bincount(pre)[own]
    return f,s,p,m,complete


def choices(size, richness, copies, complete):
    x=np.arange(len(size))>0
    yield "all",x
    yield "full",x&complete
    yield "partial",x&~complete
    yield "high",x&(copies>=5)
    yield "broad",x&(richness>=5)
    yield "inparalog",x&(size>richness*2)
    for cap in (100,150,200,250,300,400):
        yield "limit"+str(cap),x&(size<=cap)
    for n in (2,3,4,5):
        yield f"ratio{n}",x&(size<=n*richness)
        yield f"min{n}",x&(size>=n*richness)
    yield "two_clades",x&(richness>=3)&(copies>=2)
    yield "highconfidence",x
    yield "leaders",x&complete&(richness>=3)


def restore(d, original, phy, native, calls, mask, only_high=False):
    f=calls["family"]+1
    apply=mask[f]
    new=phy.astype(np.int64)
    new[apply]=calls["roots"][apply]+int(phy.max())+1
    add=apply[calls["pairs"]//d.n]
    if only_high:
        add &= calls["high"]
    extra=calls["pairs"][add]
    result=[]
    for r,base in zip(d.refs,original):
        if r.qfo:
            plus=Outcome(r,pairs=extra)
            if plus.fp & base.fp or (plus.tp & base.tp).any():
                raise ValueError("Previously inferred pair")
            after=Outcome(r,pred=plus.pred|base.pred,fp=base.fp|plus.fp)
        else:
            after=Outcome(r,groups=new)
        result.append(after)
    return result,len(extra),int(apply.sum()-len(np.unique(new[apply])))


def screen(d, src, dest, clock):
    with timed(clock,"inputs"):
        calls=validated(src)
        pre, seq, can, phy, before=controls(d)
        f,size,rich,high,complete=dimensions(d,pre,can,calls)
        native=checked(REC/f"results/R002-{d.name}","pairs.npy","pair_keys_sha")
        ids=calls["times"][:,0].astype(int)+1
        assert (size[ids]==calls["times"][:,1]).all()
    with timed(clock,"aggregate"):
        rows=[]
        for name,mask in choices(size,rich,high,complete):
            start,cpu=time.monotonic(),time.process_time()
            after,n,delta=restore(d,before["phy"],phy,native,calls,mask,name=="highconfidence")
            elapsed,cpu=time.monotonic()-start,time.process_time()-cpu
            times=calls["times"][mask[ids],2]
            results=[]
            for r,base,prop in zip(d.refs,before["phy"],after):
                diff=prop.change(base)
                if diff["lost_tp"] or diff["removed_fp"]:
                    raise AssertionError("Unexpected loss")
                results.append((diff["added_tp"],diff["added_fp"]))
                rows.append(dict(experiment=name,mode="phy",endpoint=r.name,**prop.summary,**diff,
                    added_pairs=n,group_delta=-delta,new_families=len(times),sum_family_s=float(times.sum()),
                    longest_s=float(times.max(initial=0)),scoring_wall_s=elapsed,scoring_cpu_s=cpu,
                    process_hwm_kib=resource.getrusage(0).ru_maxrss))
            print(name,len(times),n,results,flush=True)
        table(dest/"scores.tsv",rows)
    write(dest/"verified.json",dict(dataset=d.name,job=os.environ["SLURM_JOB_ID"],clock=clock,
        script=digest(__file__),source=src.name,source_sha=digest(src/"verified.json"),
        files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset")
    parser.add_argument("run")
    parser.add_argument("--input",default="R010")
    args=parser.parse_args()
    clock={}
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    with timed(clock,"controls"):
        d=Dataset(args.dataset)
    screen(d,REC/f"results/{args.input}-{d.name}",dest,clock)
