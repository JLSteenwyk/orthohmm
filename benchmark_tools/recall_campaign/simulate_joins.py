"""R191. Verify proposed cross products on the two exposed simulation panels only."""
import os
import sys
import numpy as np
import orthohmm.orthohmm
import leidenalg._c_leiden

import join_support as model
import simulate_spaced as sim
import verify_spaces as probe
from common import REC, WORKING, digest, read, timed, write, task_cpus
from family_space import compact, admissible
from lineage_bridge import BASES, projection
from panel import rows
from reference import contains
from report import table
from scope import composition
from simulate_lineage import by_bridge
from simulate_spaced import trial


def sequences(root,lengths):
    names=trial.load_accuracy_checkpoint(root/"out"/WORKING/"high_sensitivity_checkpoint")[0]
    position={g:i for i,g in enumerate(names)}
    db=sim.stack([sim.SpeciesSequences.from_fasta(p,p.name) for p in sorted((root/"input").iterdir())])
    order=np.argsort([position[g] for g in db.ids])
    db.offsets=db.offsets[order]
    db.lengths=db.lengths[order]
    if not np.array_equal(db.lengths,lengths) or len(set(db.ids))!=len(names):
        raise ValueError("Sequence order mismatch")
    db.ids=names
    return db


def proposals(pre,arms,sp,lengths,h,root):
    hit,prior=sim.inputs(root,pre,sp,lengths)
    if any(not np.array_equal(a,b) for a,b in zip(h,trial.rec.evidence.leaders(sp,*prior))):
        raise ValueError("Nonidentical secondary search")
    for mode,(primary,can,_,native) in arms.items():
        plan=trial.rec.RecoveryPlan.prepare(sp,pre,can,lengths,h,phylogenetic=mode=="phy")
        combined,_=plan.recover(primary)
        if mode=="seq":
            g=compact(trial.cores.separate_cores(combined,sp,h))
            calls=trial.closure(g,sp)
        else:
            g=compact(combined)
            calls=np.sort(np.r_[native,trial.extra_pairs(len(g),primary,g,sp,np.arange(len(g)))])
        sizes,_,_,masks=composition(g,sp)
        f=sim.model.features(sp,g,admissible(g,pre,can,primary),masks,sizes,lengths,hit,prior)
        yield mode,g,calls,list(probe.proposals(g,sp,f)),hit


def case(stage,folder,row,expected):
    pre,arms,sp,lengths,h,truth=trial.simulated(row,stage,folder)
    root=folder/f"{row['condition']}_{row['seed']}"/"seq"
    plans=list(proposals(pre,arms,sp,lengths,h,root))
    extra=np.unique(np.concatenate([v for _,_,_,items,_ in plans for _,_,v in items]))
    evidence=probe.rescore(sequences(root,lengths),sp,extra,task_cpus())
    probe.verify_overlap(len(sp),evidence,plans[0][-1])
    detail=[]
    output=[]
    for mode,g,calls,items,_ in plans:
        baseline=trial.summary(calls,truth)
        for base,info,pairs in items:
            ref=dict(stage=stage,condition=row["condition"],seed=row["seed"],mode=mode,base=base)
            f={**info,**model.features(g,sp,info,pairs,evidence)}
            bridges=list(by_bridge(g,calls,truth,sp,f))
            detail.extend(dict(**ref,**v) for v in bridges)
            for policy,take in model.policies(f).items():
                new,changed,n=projection(g,f,take)
                add=trial.extra_pairs(len(g),g,new,sp,np.flatnonzero(changed))
                if len(add)!=n:
                    raise ValueError("Inconsistent pair count")
                add=add[~contains(calls,add)]
                score=trial.summary(np.sort(np.r_[calls,add]),truth)
                change={"d_"+k:v-baseline[k] for k,v in score.items()}
                if policy=="original":
                    prior=expected.pop((stage,row["condition"],int(row["seed"]),mode,base))
                    if any(score[k]!=prior[k] for k in ("tp","fp","fn")):
                        raise ValueError("Different R187c proposal")
                chosen=np.flatnonzero(take)
                if any(sum(bridges[i][k] for i in chosen)!=change["d_"+k] for k in ("tp","fp")):
                    raise ValueError("Nonadditive bridge changes")
                output.append(dict(**ref,experiment=base+":"+policy,joins=len(chosen),additions=len(add),
                                   **score,**change))
    return output,detail


def run(dest):
    probe.validate()
    src=REC/"results/R187c-dev"
    if digest(src/"cases.tsv")!=read(src/"verified.json")["files"]["cases.tsv"]:
        raise ValueError("R187c changed")
    expected={(r["stage"],r["condition"],int(r["seed"]),r["mode"],r["experiment"]):
              {v:int(r[v]) for v in ("tp","fp","fn")} for r in rows(src/"cases.tsv") if r["experiment"] in BASES}
    if len(expected)!=203*len(BASES):
        raise ValueError("Incomplete exposure")
    dest.mkdir()
    clock={}
    data=[]
    details=[]
    for stage,folder,row in trial.sim_cases():
        if stage not in ("dev","validation"):
            raise ValueError("Use exposed cases only")
        with timed(clock,f"{stage}_{row['condition']}_{row['seed']}"):
            output,detail=case(stage,folder,row,expected)
            data.extend(output)
            details.extend(detail)
    if expected or len(data)!=203*36:
        raise ValueError("Incomplete panel")
    table(dest/"cases.tsv",data)
    table(dest/"bridges.tsv",details)
    write(dest/"verified.json",dict(dataset="dev",job=os.environ["SLURM_JOB_ID"],clock=clock,
          source=digest(__file__),method=digest(model.__file__),probe=digest(probe.__file__),
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
