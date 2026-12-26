"""R097: compare the port with all genes, not only scored reference relationships."""
import argparse
import os
import numpy as np
import orthohmm.orthohmm
import leidenalg._c_leiden
from orthohmm import family_recovery as rec,reciprocal_cores as cores
from common import REC,digest,timed,write
from reference import Dataset
from check_evidence import matches
from scope import composition
from screen_sparse import read_extra
from screen_combine import cache
from screen_bridge import get_hits
from sparse_search import representatives
import backbone as bb


def run(d,dest,clock):
    with timed(clock,"input"):
        pre=np.load(REC/f"results/R001-{d.name}/pre_refine.npy")
        seq=np.load(REC/f"results/R001-{d.name}/seq.npy")
        lengths=np.load(REC/f"results/R003-{d.name}/trace.npz")["lengths"]
        can=d.groups("candidate")
        phy=d.groups("phy")
        hits=get_hits(d)
        extra=read_extra(d,"R053")
        supplement=tuple(extra[k] for k in ("x","y","score"))
    with timed(clock,"select"):
        genes,mask=rec.representatives(seq,d.sp,lengths)
        expected,_,masks=representatives(seq,d.sp,lengths,3)
        matches("query",genes,expected)
        matches("absent",mask,masks)
    with timed(clock,"ranks"):
        leaders=rec.evidence.leaders(d.sp,hits,supplement)
    counts={}
    for mode,basis,groups in (("seq",seq,seq),("phy",can,phy)):
        with timed(clock,mode):
            plan=rec.RecoveryPlan.prepare(d.sp,pre,basis,lengths,leaders,phylogenetic=mode=="phy")
            new,active=plan.recover(groups)
            final=cores.separate_cores(new,d.sp,leaders) if mode=="seq" else new
        with timed(clock,mode+"_verify"):
            expected=cache(d,"R083",mode)
            matches(mode,new,expected["groups"])
            matches("rescue",active,expected["islands"])
            if mode=="seq":
                raw=cache(d,"R090","edges")
                comp=bb.components(d.n,raw["x"],raw["y"],raw["gap"],.15)
                desired=bb.assign(d.sp,new,comp,*bb.cores(new,d.sp,comp),leaders,10,.5,2)
                matches("cores",final,desired)
            np.save(dest/(mode+".npy"),final)
            counts[mode]=dict(groups=int(np.count_nonzero(np.bincount(final))),
                 changed=int((final!=groups).sum()),split=int((new!=final).sum()),islands=int(active.sum()))
            print(mode,counts[mode])
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=d.name,clock=clock,
          implementation={m.__name__:digest(m.__file__) for m in (rec,rec.evidence,cores)},
          source=digest(__file__),counts=counts,files={p.name:digest(p) for p in dest.iterdir()}))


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
