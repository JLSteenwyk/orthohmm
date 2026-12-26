"""R188. Test lineage checks on exposed simulations; reject an altered starting prediction."""
import os
import sys
import numpy as np
import orthohmm.orthohmm
import leidenalg._c_leiden
import lineage_bridge as model
import spaced_bridge
import simulate_spaced as sim
from common import PHY, REC, read, digest, timed, write
from family_space import compact, admissible
from reference import contains
from report import table
from scope import composition
from screen_graft import mapping
from screen_risk import sim_cases, simulated, load_accuracy_checkpoint, rec, extra_pairs, summary
from common import WORKING
from panel import rows
from types import SimpleNamespace


def contrasts(g,calls,truth,sp,f):
    for policy,take in model.policies(f).items():
        new,changed,n=model.projection(g,f,take)
        add=extra_pairs(len(g),g,new,sp,np.flatnonzero(changed))
        if len(add)!=n:
            raise ValueError("Pair closure differs")
        novel=add[~contains(calls,add)]
        score=summary(np.sort(np.r_[calls,novel]),truth)
        yield policy,take,score,len(novel)


def by_bridge(g,calls,truth,sp,f):
    order=np.argsort(g,kind="stable")
    ptr=np.r_[0,np.cumsum(np.bincount(g))]
    for i,(a,b) in enumerate(zip(f["a"],f["b"])):
        x,y=order[ptr[a]:ptr[a+1]],order[ptr[b]:ptr[b+1]]
        if np.intersect1d(sp[x],sp[y]).size:
            raise ValueError("Overlap")
        lo=np.minimum(x[:,None],y)
        hi=np.maximum(x[:,None],y)
        proposal=(lo*len(g)+hi).ravel()
        addition=proposal[~contains(calls,proposal)]
        t=int(contains(truth,addition).sum())
        yield {**{k:int(v[i]) for k,v in f.items()}, "tp":t, "fp":len(addition)-t}


def run_case(stage,folder,row,expected):
    pre,arms,sp,lengths,h,truth=simulated(row,stage,folder)
    if "phy" not in arms:
        return [],[]
    root=folder/f"{row['condition']}_{row['seed']}"
    hit,prior=sim.inputs(root/"seq",pre,sp,lengths)
    primary,can,_,native=arms["phy"]
    plan=rec.RecoveryPlan.prepare(sp,pre,can,lengths,h,phylogenetic=True)
    combined,_=plan.recover(primary)
    g=compact(combined)
    calls=np.sort(np.r_[native,extra_pairs(len(g),primary,g,sp,np.arange(len(g)))])
    baseline=summary(calls,truth)
    genes=load_accuracy_checkpoint(root/"phy"/"out"/WORKING/"high_sensitivity_checkpoint")[0]
    d=SimpleNamespace(root=root/"phy",out=root/"phy"/"out",ids={g:i for i,g in enumerate(genes)},sp=sp)
    lca=mapping(d)
    sizes,_,_,masks=composition(g,sp)
    allowed=admissible(g,pre,can,primary)
    features=spaced_bridge.features(sp,g,allowed,masks,sizes,lengths,hit,prior)
    details=[]
    output=[]
    for base in model.BASES:
        f=model.describe(base,g,sp,lca,calls,features,sizes,masks)
        ref=dict(stage=stage,condition=row["condition"],seed=row["seed"],base=base)
        bridges=list(by_bridge(g,calls,truth,sp,f))
        details.extend(dict(**ref,**r) for r in bridges)
        for policy,take,score,count in contrasts(g,calls,truth,sp,f):
            change={"d_"+k:v-baseline[k] for k,v in score.items()}
            if policy=="original":
                expected_score=expected.pop((stage,row["condition"],int(row["seed"]),base))
                if any(expected_score[k]!=score[k] for k in ("tp","fp","fn")):
                    raise ValueError("R187c replay mismatch")
            chosen=np.flatnonzero(take)
            if any(sum(bridges[i][k] for i in chosen)!=change["d_"+k] for k in ("tp","fp")):
                raise ValueError("Per-bridge disagreement")
            output.append(dict(**ref,experiment=base+":"+policy,mode="phy",additions=count,
                               joins=len(chosen),**score,**change))
    return details,output


def main(dest):
    sim.validate()
    prior=REC/"results/R187c-dev"
    if digest(prior/"cases.tsv")!=read(prior/"verified.json")["files"]["cases.tsv"]:
        raise ValueError("Changed R187c scores")
    expected={(r["stage"],r["condition"],int(r["seed"]),r["experiment"]):{v:int(r[v]) for v in ("tp","fp","fn")}
              for r in rows(prior/"cases.tsv") if r["experiment"] in model.BASES and r["mode"]=="phy"}
    if len(expected)!=98*len(model.BASES):
        raise ValueError("Expected previous development panel")
    dest.mkdir()
    clock={}
    output,details=[],[]
    for stage,folder,row in sim_cases():
        if stage not in ("dev","validation"):
            raise ValueError("Development only")
        with timed(clock,f"{stage}_{row['condition']}_{row['seed']}"):
            bridges,cases=run_case(stage,folder,row,expected)
            output.extend(cases)
            details.extend(bridges)
    if expected:
        raise ValueError("Missing cases")
    table(dest/"cases.tsv",output)
    table(dest/"bridges.tsv",details)
    write(dest/"verified.json",dict(dataset="dev",job=os.environ["SLURM_JOB_ID"],clock=clock,
          source=digest(__file__),method=digest(model.__file__),driver=digest(sim.__file__),
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    main(REC/"results"/sys.argv[1])
