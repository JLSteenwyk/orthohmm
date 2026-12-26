"""R135: reconstruct from exposure-blind supports; verify post-port output for every gene."""
import argparse
import numpy as np
import orthohmm.orthohmm
import leidenalg._c_leiden
from orthohmm import family_recovery as rec,reciprocal_cores
from common import REC,read,timed,digest
from screen_combine import cache
from screen_sparse import read_extra
from screen_bridge import get_hits
from reference import Dataset
from candidate import run
from copied_taxa import votes,vetoes


def reconstruct(d,mode,control,label,source):
    pre,seq,can,phy,before=control
    groups=seq if mode=="seq" else phy
    basis=seq if mode=="seq" else can
    prior=cache(d,"R083",mode)
    lengths=np.load(REC/f"results/R003-{d.name}/trace.npz")["lengths"]
    extra=read_extra(d,source)
    leaders=rec.evidence.leaders(d.sp,get_hits(d),tuple(extra[k] for k in ("x","y","score")))
    plan=rec.RecoveryPlan.prepare(d.sp,pre,basis,lengths,leaders,phylogenetic=mode=="phy")
    new,active=plan.recover(groups)
    if not np.array_equal(active,prior["islands"]):
        raise ValueError("Island changed")
    if mode=="seq":
        new=reciprocal_cores.separate_cores(new,d.sp,leaders)
        folder=REC/f"results/R097-{d.name}"
        if read(folder/"verified.json")["files"]["seq.npy"]!=digest(folder/"seq.npy"):
            raise ValueError("Changed sequence control")
        wanted=np.load(folder/"seq.npy")
        keys=np.empty(0,np.int64)
    else:
        edges=votes(leaders,basis)
        revert=dict(vetoes(groups,prior["groups"],d.sp,active,edges))[label]
        wanted=np.where(revert,groups,prior["groups"])
        # No reverted projection can leave a new cross-source pair in place.
        keys=prior["keys"]
        keys=keys[wanted[keys//d.n]==wanted[keys%d.n]]
        if np.any(revert&active) or np.any(np.diff(keys)<=0):
            raise ValueError("Invalid group or pair reversion")
    if not np.array_equal(new,wanted):
        raise ValueError(("Membership change",int(np.sum(new!=wanted))))
    return dict(groups=new,keys=keys,changed=np.bincount(new)[new]!=np.bincount(groups)[groups],islands=active)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("dataset")
    p.add_argument("run")
    args=p.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    clock={}
    with timed(clock,"data"):
        d=Dataset(args.dataset)
    run(d,dest,clock,"R134-supported","R053",reconstruct)
