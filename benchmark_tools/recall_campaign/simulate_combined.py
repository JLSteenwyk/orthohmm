"""R213. Exposed paired simulations: root-family membership and native calls are distinct."""
import os
import sys

import numpy as np
import orthohmm.orthohmm
import leidenalg._c_leiden
from numba import set_num_threads
from Bio import Phylo

from common import REC,WORKING,PHY,read,write,timed,digest
from panel import rows
from report import table
from graft import ancestral_table
from combinations_panel import memberships
from teacher_evidence import domains
from stress_cli import validate
import event_transfer as event
import screen_risk as trial


def families(names,truth):
    if truth["scope"]!="root-origin duplication/loss histories; no transfer":
        raise ValueError("Not ancestral families")
    mapping={}
    for i,group in enumerate(truth["families"].values()):
        for gene in group:
            if gene in mapping:
                raise ValueError("Ambiguous ancestral family")
            mapping[gene]=i
    if set(mapping)!=set(names):
        raise ValueError("Incomplete ancestral assignment")
    return np.array([mapping[x] for x in names],np.int64)


def membership_score(groups,truth):
    def pairs(labels):
        n=np.unique(labels,return_counts=True)[1]
        return int(np.sum(n*(n-1))//2)
    n=pairs(groups)
    m=pairs(truth)
    shared=pairs(groups.astype(np.int64)*(int(truth.max())+1)+truth)
    return dict(tp=shared,fp=n-shared,fn=m-shared,precision=shared/n if n else 0.,
                recall=shared/m,f1=2*shared/(n+m))


def event_and_group(folder,names,sp,phy,native,pre,seq,can,g,lengths,hits):
    state,indices=event.setup(folder,names,sp,phy)
    records=[event.family(state,i)[0] for i in indices]
    if records:
        data=np.concatenate(records)
        extra=event.proposal(data[np.argsort(data["key"])],sp,phy,native)
    else:
        extra=np.empty(0,np.int64)
    species={int(sp[state[4][k]]):v for k,v in state[5].items()}
    lca=ancestral_table(Phylo.read(folder/"out"/PHY/"species_tree.rooted.nwk","newick"),species)
    updated=memberships(phy,pre,seq,can,g,sp,lca,lengths,hits)
    return updated,extra


def differences(test,control):
    return {**test,**{"control_"+k:v for k,v in control.items()},
            **{"d_"+k:test[k]-v for k,v in control.items()}}


def one(stage,folder,row,expected):
    pre,arms,sp,lengths,h,truth=trial.simulated(row,stage,folder)
    if "phy" not in arms:
        return []
    phy,can,_,orig=arms["phy"]
    g,_=trial.rec.RecoveryPlan.prepare(sp,pre,can,lengths,h,phylogenetic=True).recover(phy)
    added=trial.extra_pairs(len(sp),phy,g,sp,np.arange(len(g)))
    prior=np.sort(np.r_[orig,added])
    base=trial.summary(prior,truth)
    key=stage,row["condition"],int(row["seed"])
    if tuple(base[k] for k in ("tp","fp","fn"))!=expected.pop(key):
        raise ValueError("R133 baseline mismatch")
    label,raw,*_=trial.case_inputs(row,stage)
    where=folder/label
    names,_,x,y,s=trial.load_accuracy_checkpoint(where/"seq"/"out"/WORKING/"high_sensitivity_checkpoint")
    teacher,free=domains(pre,can,sp)
    if free.any():
        raise ValueError("These small tests cannot validate learned transfers")
    adjusted,t=event_and_group(where/"phy",names,sp,phy,orig,pre,pre,can,g,lengths,(x,y,s))
    f=families(names,raw)
    info=dict(stage=stage,condition=row["condition"],seed=int(row["seed"]),genes=len(names),
          free=int(free.sum()),changed_groups=len(np.unique(g))-len(np.unique(adjusted)),added=len(t))
    return [dict(**info,endpoint="native",**differences(trial.summary(np.sort(np.r_[prior,t]),truth),base)),
            dict(**info,endpoint="ancestral",**differences(membership_score(adjusted,f),membership_score(g,f)))]


def run(dest):
    dest.mkdir()
    validate()
    path=REC/"results/R133-dev"
    if digest(path/"scores.tsv")!=read(path/"verified.json")["files"]["scores.tsv"]:
        raise ValueError("R133 changed")
    expected={(r["stage"],r["condition"],int(r["seed"])):tuple(int(r[k]) for k in ("tp","fp","fn"))
             for r in rows(path/"scores.tsv") if r["mode"]=="phy" and r["experiment"]=="few_and_unseen"}
    data=[]
    clock={}
    attempts=0
    for stage,folder,row in trial.sim_cases():
        if stage not in ("dev","validation"):
            raise ValueError("Never expose holdouts")
        attempts+=1
        with timed(clock,f"{stage}_{row['condition']}_{row['seed']}"):
            data.extend(one(stage,folder,row,expected))
    if expected or attempts!=105:
        raise ValueError("Missing simulations")
    table(dest/"scores.tsv",data)
    write(dest/"verified.json",dict(dataset="dev",clock=clock,job=os.environ["SLURM_JOB_ID"],
          attempts=attempts,source=digest(__file__),events=digest(event.__file__),
          files={"scores.tsv":digest(dest/"scores.tsv")}))


if __name__=="__main__":
    set_num_threads(1)
    run(REC/"results"/sys.argv[1])
