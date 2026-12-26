"""R124. Test projected pair rescue on developmental simulations with fixed marker trees."""
import argparse
import os
import numpy as np
import orthohmm.orthohmm
import leidenalg._c_leiden
from orthohmm import phylogeny_pipeline as pp
from common import REC,WORKING,PHY,read,write,digest,timed
from report import table
import screen_risk as risk
import cross_support
from guard_events import events
from screen_events import confirm,choices
from quartets import chars,alignment_scores,quartet
from reference import contains


def panel(folder,sp,can,g,native):
    path=folder/"out"/PHY
    p=folder/"out"/WORKING
    names=(p/"high_sensitivity_checkpoint"/"gene_names.txt").read_text().splitlines()
    ids={k:i for i,k in enumerate(names)}
    files=sorted(f.name for f in (folder/"input").iterdir())
    species=pp._load_sequence_data(str(folder/"input"),files)[1]
    config=pp.PhylogenyConfig(mode="reconcile",root_duplication_rule="species_overlap",
                      pair_orthology_rule="positive_paralogy",species_tree_rooting="min_variance")
    tree=pp.parse_species_tree(path/"species_tree.rooted.nwk",files).tree
    families=[(f"Family{i:07d}",group) for i,group in enumerate(pp._read_clusters(p/"phylogeny_candidate_superfamilies.txt"))]
    constraints=pp._local_constraints(families,read(p/"phylogeny_candidate_merges.json"))
    event_rows=[]
    evidence=[]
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
        data=data[data["codes"]>2]
        a,b=np.divmod(data["keys"],len(g))
        if not len(a):
            continue
        aligned=chars(path,name+".faa",idx,names)
        score=alignment_scores(aligned)
        evidence.append(quartet(score,sp[idx],np.searchsorted(idx,a),np.searchsorted(idx,b)))
        event_rows.append(data)
    if not evidence:
        return None
    scores=np.concatenate(evidence)
    records=np.concatenate(event_rows)
    return scores,{k:records[k] for k in records.dtype.names}


def evaluate(row,stage,folder,dest):
    name=f"{row['condition']}_{row['seed']}"
    phy=folder/name/"phy"
    if read(folder/name/"phy.json")["status"]!="complete":
        return []
    pre,arms,sp,lengths,h,truth=risk.simulated(row,stage,folder)
    g,can,control,orig=arms["phy"]
    baseline=risk.summary(control,truth)
    q=panel(phy,sp,can,g,orig)
    if q is not None:
        scores,data=q
        vote,other=confirm(data["keys"],sp,h)
        variants={tag:data["keys"][mask] for tag,mask in choices(scores,data,vote,other)}
    else:
        blank=np.zeros(0)
        variants={tag:np.empty(0,np.int64) for tag,_ in choices(np.empty((0,7)),
               dict(codes=blank,taxa=blank,copies=blank,support=blank,shadow=blank,mapping=blank.astype(bool)),blank,blank)}
    outputs=[]
    for policy,new in cross_support.trials(pre,g,can,sp,lengths,h,"phy"):
        if policy not in ("unrestricted","2_few_votes"):
            continue
        added=risk.extra_pairs(len(sp),g,new,sp,np.arange(len(g)))
        initial=np.sort(np.r_[orig,added])
        known=risk.summary(initial,truth)
        for name,extra in variants.items():
            out=risk.summary(np.sort(np.r_[initial,extra]),truth)
            outputs.append(dict(stage=stage,condition=row["condition"],seed=row["seed"],mode="phy",
                  experiment=policy+":"+name,**out,**{"d_"+k:out[k]-v for k,v in baseline.items()},
                  new_tp=out["tp"]-known["tp"],new_fp=out["fp"]-known["fp"]))
    return outputs


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("run")
    args=p.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    clock={}
    rows=[]
    for stage,base,row in risk.sim_cases():
        with timed(clock,f"{stage}_{row['condition']}_{row['seed']}"):
            rows.extend(evaluate(row,stage,base,dest))
    table(dest/"scores.tsv",rows)
    write(dest/"verified.json",dict(dataset="dev",clock=clock,job=os.environ["SLURM_JOB_ID"],
        source="R034,R102",code=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))
