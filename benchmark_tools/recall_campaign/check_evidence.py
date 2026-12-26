"""R070. Validate the application's sparse representation on all available hit rows."""
import argparse
import os
import numpy as np
from orthohmm import recovery_evidence as impl
from common import REC,digest,timed,write
from reference import Dataset
from scope import composition
from screen_combine import cache
from screen_coherent import seed_evidence
from screen_sparse import read_extra


def matches(key,observed,expected):
    if not np.array_equal(observed,expected):
        raise ValueError(f"{key} differs: {observed.shape} vs {expected.shape}")


def run(d,dest,clock):
    with timed(clock,"prepare"):
        pre=np.load(REC/f"results/R001-{d.name}/pre_refine.npy")
        seq=np.load(REC/f"results/R001-{d.name}/seq.npy")
        can=d.groups("candidate")
        phy=d.groups("phy")
        hits=tuple(np.load(d.checkpoint/("hit_"+k+".npy"),mmap_mode="r") for k in ("queries","targets","scores"))
        extra=read_extra(d,"R025")
        more=tuple(extra[k] for k in ("x","y","score"))
        # Include repeated hits in this score table; the secondary search can rediscover a primary hit.
        again=tuple(np.concatenate((a,b[:1000])) for a,b in zip(more,hits))
        raw=seed_evidence(d)
    with timed(clock,"ranks"):
        h=impl.leaders(d.sp,hits,again)
        print(len(h.target),len(hits[0]),"stored vs all hits")
    examples={}
    for name,g in (("seq",seq),("phy",can)):
        with timed(clock,name):
            size,_,_,masks=composition(g,d.sp)
            links,(x,y,weights)=impl.collect(d.sp,h,g,pre,size,masks)
        with timed(clock,name+"_verify"):
            a,b,w,ratio=raw
            free=size[g]==1
            subset=free[a]&free[b]
            matches("left",x,a[subset])
            matches("right",y,b[subset])
            matches("copies",weights,w[subset,:5])
            reference=cache(d,"R026",name+"3")
            eligible=~reference["split"]
            full=size[can]==np.bincount(phy)[phy] if name=="phy" else np.ones(d.n,bool)
            use=full[links.left]&full[links.right]
            for field,value in zip(("x","y","score","gap","copy","reciprocal"),links):
                matches(field,value[use],reference[field][eligible])
            examples[name]=dict(links=int(use.sum()),copies=len(x),rows=len(links.left))
            print(name,examples[name])
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=d.name,clock=clock,
          code=digest(__file__),app=digest(impl.__file__),evidence=examples,
          rows=len(h.target),hits=len(hits[0]),supplement=len(more[0])))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("dataset")
    p.add_argument("run")
    args=p.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    clock={}
    with timed(clock,"load"):
        d=Dataset(args.dataset)
    run(d,dest,clock)
