"""R192. Evaluate matching subsets after full cross-product verification."""
import os
import sys
import time

import numpy as np
import orthohmm.orthohmm
import leidenalg._c_leiden

import join_support as model
import verify_spaces as probe
from candidate import extra_pairs
from common import REC, timed, read, write, digest
from family_space import compact
from lineage_bridge import BASES, projection
from panel import rows
from reference import Dataset, contains
from report import table
from scores import Outcome, fragmentation, group_stats
from screen_combine import cache
from screen_inparalogs import addition
from screen_islands import controls


def evaluate(d,mode,evidence,old):
    selected=cache(d,"R135",mode)
    g=compact(selected["groups"])
    native=selected.get("keys")
    current=[Outcome(r,pairs=native) if mode=="phy" and r.qfo else Outcome(r,groups=g) for r in d.refs]
    for base,info,pairs in probe.proposals(g,d.sp,cache(d,"R186",mode)):
        f={**info,**model.features(g,d.sp,info,pairs,evidence)}
        for policy,take in model.policies(f).items():
            t,c=time.monotonic(),time.process_time()
            new,changed,n=projection(g,f,take)
            extra=np.sort(extra_pairs(len(g),g,new,d.sp,np.flatnonzero(changed)))
            cost=dict(wall_s=time.monotonic()-t,cpu_s=time.process_time()-c)
            if (len(extra)!=n or np.any(np.diff(extra)<=0) or
                    (mode=="phy" and contains(native,extra).any())):
                raise ValueError("Unexpected closure")
            stats=group_stats(new,d.sp)
            total=len(native)+n if mode=="phy" else stats["cross_pairs"]
            for r,control,chosen in zip(d.refs,old[mode],current):
                run=addition(r,chosen,extra) if mode=="phy" and r.qfo else Outcome(r,groups=new)
                delta=run.change(chosen)
                if delta["lost_tp"] or delta["removed_fp"]:
                    raise ValueError("Not additive")
                tag=dict(experiment=base+":"+policy,mode=mode,endpoint=r.name)
                full=dict(**tag,**run.summary,**run.change(control),**stats,**fragmentation(r,new),
                          native=total,extra_pairs=n,joins=int(take.sum()),**cost,
                          **{"vs_selected_"+k:v for k,v in delta.items()})
                # Generous bound: allow individual new TP without their induced errors.
                upper=Outcome(r,pred=run.pred,fp=chosen.fp)
                yield full,dict(**tag,admitted=n,reciprocals=f["supported"][take].sum(),
                      supported_components=f["components"][take].sum(),recovered=delta["added_tp"],
                      upper_f1=upper.score[2],upper_gain=upper.score[2]-chosen.score[2])


def verify_previous(d,dest):
    src=REC/f"results/R186-{d.name}"
    if digest(src/"scores.tsv")!=read(src/"verified.json")["files"]["scores.tsv"]:
        raise ValueError("Changed R186")
    prior={(v["experiment"],v["mode"],v["endpoint"]):v for v in rows(src/"scores.tsv") if v["experiment"] in BASES}
    for v in rows(dest/"scores.tsv"):
        base,policy=v["experiment"].split(":")
        if policy!="original":
            continue
        previous=prior.pop((base,v["mode"],v["endpoint"]))
        for k in ("tp","fp","fn","precision","recall","f1","groups","joins","extra_pairs","native"):
            if v[k]!=previous[k]:
                raise ValueError("Changed R186: "+k)
    if prior:
        raise ValueError("Missing endpoint")


def run(name,dest):
    probe.validate()
    dest.mkdir()
    clock={}
    with timed(clock,"inputs"):
        d=Dataset(name)
        old=controls(d)[-1]
        evidence=cache(d,"R190","evidence")
    scores=[]
    upper=[]
    for mode in ("seq","phy"):
        with timed(clock,mode):
            for record,bound in evaluate(d,mode,evidence,old):
                scores.append(record)
                upper.append(bound)
    table(dest/"scores.tsv",scores)
    table(dest/"upper.tsv",upper)
    verify_previous(d,dest)
    write(dest/"verified.json",dict(dataset=name,job=os.environ["SLURM_JOB_ID"],clock=clock,
          code=digest(__file__),method=digest(model.__file__),probe=digest(probe.__file__),
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
