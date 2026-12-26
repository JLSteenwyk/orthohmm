"""Scores and a deliberately optimistic no-error counterfactual for R186."""
import os
import sys
import time
import numpy as np

import spaced_bridge as model
from candidate import extra_pairs
from common import REC, timed, write, digest
from family_space import compact, admissible, edge_keys
from reference import Dataset
from report import table
from scores import Outcome, fragmentation, group_stats
from scope import composition
from screen_bridge import get_hits
from screen_combine import cache
from screen_graft import plus
from screen_islands import controls
from screen_sparse import read_extra
from stages import checked


def source_data(d):
    prior=get_hits(d)
    extra=read_extra(d,"R053")
    new=cache(d,"R185","hits")
    mask=new["old"]==0
    f={k:v[mask] for k,v in new.items()}
    existing=[prior,tuple(extra[k] for k in ("x","y","score"))]
    f["gap"],f["reciprocal"]=model.margins(d.sp,existing+[tuple(f[k] for k in ("x","y","score"))])
    return f,existing


def optimistic(r,control,g,f):
    scope = r.positive & r.eligible & ~control.tp
    keys=edge_keys(g,r.x,r.y)
    out=[]
    for name,mask in (("unfiltered",f["old_hits"]>=0),("hit_free",f["old_hits"]==0),
                      ("dominant",f["gap"]>=.15),("matched",(f["gap"]>=.15)&(f["ratio"]>=.75))):
        grant = scope&np.isin(keys,np.unique(f["key"][mask]))
        possible = Outcome(r,pred=control.pred|grant,fp=control.fp)
        out.append(dict(endpoint=r.name,scope=name,edges=int(mask.sum()),
                   recovered_ceiling=int(grant.sum()),groups=len(np.unique(keys[grant])),
                   upper_f1=possible.score[2],upper_gain=possible.score[2]-control.score[2]))
    return out


def compare(d,mode,old,chosen,g,f,n,masks):
    current = [Outcome(r,pairs=chosen["keys"]) if mode=="phy" and r.qfo else Outcome(r,groups=g)
               for r in d.refs]
    for tag,use,veto in model.policies(f):
        start=time.monotonic(),time.process_time()
        membership,affected,extra,joins=model.assemble(f,use,veto,g,n,masks)
        cost=dict(wall_s=time.monotonic()-start[0],cpu_s=time.process_time()-start[1])
        stats=group_stats(membership,d.sp)
        native=len(chosen["keys"])+extra if mode=="phy" else stats["cross_pairs"]
        verify=None
        if mode=="phy" and d.name=="qfo" and tag=="all_0.5_any":
            more=extra_pairs(d.n,g,membership,d.sp,np.flatnonzero(affected))
            verify=np.union1d(chosen["keys"],more)
            if len(verify)!=native:
                raise ValueError("Unexpected duplicates")
        for r,baseline,reference in zip(d.refs,old[mode],current):
            result=(plus(r,reference,g,membership,affected) if mode=="phy" and r.qfo
                    else Outcome(r,groups=membership))
            if verify is not None:
                other=Outcome(r,pairs=verify)
                if not np.array_equal(result.pred,other.pred) or result.fp!=other.fp:
                    raise ValueError("Native cross-pair disagreement")
            change=result.change(reference)
            if change["lost_tp"] or change["removed_fp"]:
                raise ValueError("Unexpected deletion")
            yield dict(experiment=tag,mode=mode,endpoint=r.name,**result.summary,
                       **result.change(baseline),**stats,**fragmentation(r,membership),native=native,
                       extra_pairs=extra,joins=joins,**{"vs_selected_"+k:v for k,v in change.items()},**cost)


def run(dataset,dest):
    dest.mkdir()
    clock={}
    with timed(clock,"load"):
        d=Dataset(dataset)
        pre,seq,can,phy,old=controls(d)
        lengths=checked(REC/f"results/R003-{dataset}","trace.npz","trace")["lengths"]
    with timed(clock,"evidence"):
        hits,prior=source_data(d)
    output=[]
    upper=[]
    for mode in ("seq","phy"):
        with timed(clock,mode+"_features"):
            chosen=cache(d,"R135",mode)
            g=compact(chosen["groups"])
            ok=admissible(g,pre,can,phy) if mode=="phy" else admissible(g,pre,seq,seq)
            n,_,_,masks=composition(g,d.sp)
            f=model.features(d.sp,g,ok,masks,n,lengths,hits,prior)
            np.savez(dest/(mode+".npz"),**f)
            for r in d.refs:
                current=(Outcome(r,pairs=chosen["keys"]) if mode=="phy" and r.qfo else Outcome(r,groups=g))
                upper.extend(dict(mode=mode,**v) for v in optimistic(r,current,g,f))
        with timed(clock,mode+"_score"):
            output.extend(compare(d,mode,old,chosen,g,f,n,masks))
    table(dest/"scores.tsv",output)
    table(dest/"upper.tsv",upper)
    write(dest/"verified.json",dict(dataset=dataset,job=os.environ["SLURM_JOB_ID"],clock=clock,
          method=digest(model.__file__),source=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
