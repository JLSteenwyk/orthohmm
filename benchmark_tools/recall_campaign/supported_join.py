"""R131/132. Test voting on individual multicopy bridges rather than whole parents."""
import argparse
import os
import numpy as np
import orthohmm.orthohmm
import leidenalg._c_leiden
import screen_risk as study
from common import REC,digest,write
from report import table
from orthohmm.family_recovery import _unite,composition,_copies


def possibilities(g,candidates,plan):
    sp,L,H,phy=plan.species,plan.links,plan.lengths,plan.phylogenetic
    size,rich,masks=composition(g,sp)
    intact=np.bincount(candidates)[candidates]==size[g]
    x,y=L.left,L.right
    select=(intact[x]&intact[y]&(L.gap>=.15)&
           (np.minimum(H[x],H[y])>=(.75 if phy else .5)*np.maximum(H[x],H[y])))
    if not phy:
        select&=L.copy_margin>=0
    idx=np.flatnonzero(select)
    key=np.minimum(g[x[idx]],g[y[idx]]).astype(np.int64)*len(size)+np.maximum(g[x[idx]],g[y[idx]])
    order=np.argsort(key,kind="stable")
    pairs,start,count=np.unique(key[order],return_index=True,return_counts=True)
    a,b=np.divmod(pairs,len(size))
    rows=idx[order]
    w=L.score[rows]*(1+L.gap[rows])*(1+L.reciprocal[rows])
    strength=np.add.reduceat(w,start)/np.sqrt(size[a]*size[b])
    n=np.add.reduceat(1+L.reciprocal[rows].astype(np.int32),start)
    mutual=np.logical_or.reduceat(L.reciprocal[rows],start)
    forward=np.logical_or.reduceat(g[x[rows]]==np.repeat(a,count),start)
    reverse=np.logical_or.reduceat(g[x[rows]]==np.repeat(b,count),start)
    safer=np.logical_or.reduceat(L.copy_margin[rows]>=0,start)
    broad=mutual|(forward&reverse)
    votes={
       "mutual":mutual, "either_direction":broad, "second":count>=2, "strong":safer,
       "repeated":n>=3, "symmetric":broad&(count>=2), "both":mutual&(count>=2),
       "several":count>=np.minimum(rich[a],rich[b]),
       "diverse":n>=np.maximum(rich[a],rich[b]), "nocopy":safer|(count>=2),
       "multitaxon":n>=rich[a]+rich[b],
    }
    baseline=np.ones(len(a),bool)
    if not phy:
        baseline&=size[a]+size[b]<=3*(rich[a]+rich[b])
    rank=np.lexsort((b,a,-strength))
    roots,active=_copies(sp,plan.copies,phy)
    def merge(valid):
        relevant=rank[(valid&baseline)[rank]]
        topology=_unite(a[relevant],b[relevant],size.copy(),masks.copy())[g]
        topology[active]=g[roots[active]]
        return topology
    yield "unrestricted",merge(baseline)
    for label,supported in votes.items():
        multiple=(size[a]>rich[a]).astype(int)+(size[b]>rich[b])
        for level in (1,2):
            yield f"{level}_{label}",merge(supported|(multiple<level))


def trials(pre,g,can,sp,lengths,h,mode):
    plan=study.rec.RecoveryPlan.prepare(sp,pre,can,lengths,h,phylogenetic=mode=="phy")
    for label,proposed in possibilities(g,can,plan):
        yield label,study.cores.separate_cores(proposed,sp,h) if mode=="seq" else proposed


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("dataset")
    p.add_argument("run")
    args=p.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    study.trials=trials
    clock={}
    records=study.simulations(clock) if args.dataset=="dev" else study.real(args.dataset,clock)
    table(dest/"scores.tsv",records)
    write(dest/"verified.json",dict(dataset=args.dataset,clock=clock,job=os.environ["SLURM_JOB_ID"],
          code=digest(__file__),driver=digest(study.__file__),source="R083,R053,R034,R102",
          files={p.name:digest(p) for p in dest.iterdir()}))
