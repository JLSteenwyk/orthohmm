"""R171. Measure R170 contributions only on previously exposed simulations."""
import argparse
import os

import numpy as np
import orthohmm.orthohmm
import leidenalg._c_leiden
from orthohmm import phylogeny_pipeline as pp

from common import REC, WORKING, PHY, read, write, timed, digest
from guard_events import events
from quartets import chars, alignment_scores, quartet
from reference import contains
from screen_events import confirm
import screen_risk as trial
from panel import rows
from report import table
import relative_divergence as model


def evidence(folder,sp,can,g,native,leaders):
    path=folder/"out"/PHY
    p=folder/"out"/WORKING
    names=(p/"high_sensitivity_checkpoint"/"gene_names.txt").read_text().splitlines()
    ids={v:i for i,v in enumerate(names)}
    files=sorted(f.name for f in (folder/"input").iterdir())
    species=pp._load_sequence_data(str(folder/"input"),files)[1]
    config=pp.PhylogenyConfig(mode="reconcile",root_duplication_rule="species_overlap",
                      pair_orthology_rule="positive_paralogy",species_tree_rooting="min_variance")
    tree=pp.parse_species_tree(path/"species_tree.rooted.nwk",files).tree
    families=[(f"Family{i:07d}",f) for i,f in enumerate(pp._read_clusters(p/"phylogeny_candidate_superfamilies.txt"))]
    constraints=pp._local_constraints(families,read(p/"phylogeny_candidate_merges.json"))
    event_rows=[]
    aligned=[]
    for i,(name,genes) in enumerate(families):
        if not pp.family_requires_reconciliation(genes,species):
            continue
        raw=(path/"gene_trees"/(name+".raw.nwk")).read_text()
        _,out=pp._choose_reconciliation(raw,name,genes,tree,{k:species[k] for k in genes},
                          config,True,False,constraints.get(name,()))
        idx=np.sort([ids[v] for v in genes])
        if not (can[idx]==i).all():
            raise ValueError("Changed candidate")
        data=events(out.reconciliation.nodes,ids,sp,len(g),g)
        if not np.array_equal(contains(native,data["keys"]),data["codes"]<=2):
            raise ValueError("Wrong event")
        if not len(data):
            continue
        a,b=np.divmod(data["keys"],len(g))
        seq=chars(path,name+".faa",idx,names)
        sim=alignment_scores(seq)
        aligned.append(quartet(sim,sp[idx],np.searchsorted(idx,a),np.searchsorted(idx,b)))
        event_rows.append(data)
    if event_rows:
        collected=np.concatenate(event_rows)
        event={k:collected[k] for k in collected.dtype.names}
        q=np.concatenate(aligned)
    else:
        event={k:np.empty(0,np.int64) for k in ("keys","codes","taxa","copies","shadow")}
        q=np.empty((0,7))
    rates=model.residuals(event["keys"],sp,g,q[:,0],event["codes"]==1)
    omitted=event["codes"]>2
    candidate={k:v[omitted] for k,v in event.items()}
    support={k:v[omitted] for k,v in rates.items()}
    vote,other=confirm(candidate["keys"],sp,leaders)
    calls={tag:candidate["keys"][m] for tag,m in model.rules(support,q[omitted],candidate,vote,other)}
    return calls,int(omitted.sum()),int(support["complete"].sum())


def run_case(stage,folder,row,expected):
    pre,arms,sp,lengths,h,truth=trial.simulated(row,stage,folder)
    if "phy" not in arms:
        return []
    g,can,control,orig=arms["phy"]
    new,_=trial.rec.RecoveryPlan.prepare(sp,pre,can,lengths,h,phylogenetic=True).recover(g)
    added=trial.extra_pairs(len(sp),g,new,sp,np.arange(len(g)))
    reference=np.sort(np.r_[orig,added])
    base=trial.summary(reference,truth)
    key=stage,row["condition"],int(row["seed"])
    if tuple(base[k] for k in ("tp","fp","fn"))!=expected.pop(key):
        raise ValueError("R133 confirmation failed")
    name=f"{row['condition']}_{row['seed']}"
    proposals,n,covered=evidence(folder/name/"phy",sp,can,g,orig,h)
    results=[]
    for method,keys in proposals.items():
        out=trial.summary(np.sort(np.r_[reference,keys]),truth)
        results.append(dict(stage=stage,mode="phy",experiment=method,condition=row["condition"],
                  seed=row["seed"],withheld=n,usable=covered,**out,
                  **{"d_"+k:out[k]-val for k,val in base.items()}))
    return results


def run(dest):
    dest.mkdir(parents=True)
    clock={}
    path=REC/"results/R133-dev"
    if digest(path/"scores.tsv")!=read(path/"verified.json")["files"]["scores.tsv"]:
        raise ValueError("R133 changed")
    expected={(r["stage"],r["condition"],int(r["seed"])):tuple(int(r[k]) for k in ("tp","fp","fn"))
             for r in rows(path/"scores.tsv") if r["mode"]=="phy" and r["experiment"]=="few_and_unseen"}
    data=[]
    attempts=0
    for stage,folder,row in trial.sim_cases():
        if stage not in ("dev","validation"):
            raise ValueError("Do not expose holdouts")
        attempts+=1
        with timed(clock,f"{stage}_{row['condition']}_{row['seed']}"):
            data.extend(run_case(stage,folder,row,expected))
    if expected or attempts!=105:
        raise ValueError("Missing simulations")
    table(dest/"scores.tsv",data)
    write(dest/"verified.json",dict(dataset="dev",clock=clock,job=os.environ["SLURM_JOB_ID"],
          attempts=attempts,source=digest(__file__),method=digest(model.__file__),
          files={"scores.tsv":digest(dest/"scores.tsv")}))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("run")
    args=p.parse_args()
    run(REC/f"results/{args.run}")
