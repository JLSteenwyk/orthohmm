"""YGOB transfer on novel taxa. Co-membership, not a resolved-pair score."""
import argparse
from itertools import combinations
import os
import numpy as np
from common import ARCHIVE,REC,PHY,WORKING,read,write,read_groups,labels,frozen,digest,timed
from fresh_verify import inputs,projected_groups,checked_projection,native_pairs
from report import table
import replay_ygob as ygob
from benchmark_tools.score_ygob_groups import paired_bootstrap,score_groups,read_predictions,membership


def groups(folder,mode):
    if mode=="phy":
        return read_predictions(folder/"out"/PHY/ygob.HOGS,"root_hogs")
    return read_predictions(folder/"out/orthohmm_orthogroups.txt","named_groups")


def projected(groups,known):
    return {tuple(sorted((a,b))) for part in groups.values()
            for a,b in combinations([v for v in part if v in known],2)}


def change(truth,old,new):
    before,after=old&truth,new&truth
    gain,loss=new-old,old-new
    return dict(retained_tp=len(before&after),retained_fp=len((old&new)-truth),
                added_tp=len(gain&truth),added_fp=len(gain-truth),
                lost_tp=len(loss&truth),removed_fp=len(loss-truth),
                marginal_precision=len(gain&truth)/len(gain) if gain else None)


def analyze(mode,root,receipt,pillars,universe,dest,clock):
    with timed(clock,mode+"_verify"):
        log=inputs(root)
        if log["dataset"]!="ygob" or log["mode"]!=mode:
            raise ValueError("Unexpected dataset")
        p=root/"out"/WORKING/"high_sensitivity_checkpoint"
        ids={g:i for i,g in enumerate((p/"gene_names.txt").read_text().splitlines())}
        sp=np.load(p/"gene_to_species.npy")
        if set(ids)!=universe:
            raise ValueError("Wrong target proteomes")
        g=projected_groups(root,ids)
        if mode=="phy":
            pairs=native_pairs(root/"out"/PHY/"orthohmm_pairwise_orthologs.tsv",ids,sp)
            log.update(checked_projection(root/"out",ids,sp,g,pairs))
            log.update(native_pairs=len(pairs))
        write(dest/(mode+"_verified.json"),log)
    with timed(clock,mode+"_pillars"):
        truth=projected(pillars,universe)
        known=set(membership(pillars))
        scores,observed={},{}
        results=[]
        for label,folder in (("control",frozen("ygob",mode)),("recovery",root)):
            calls=groups(folder,mode)
            checked=ygob.assess(calls,pillars,universe)
            score=score_groups(calls,pillars,universe)
            if checked!={k:v for k,v in score.items() if k!="records"}:
                raise ValueError("Score mismatch")
            observed[label]=projected(calls,known)
            if score["counts"]!=dict(tp=len(observed[label]&truth),fp=len(observed[label]-truth),
                                     fn=len(truth-observed[label])):
                raise ValueError("Changed pillar membership counts")
            owners=membership(calls)
            pieces=[len({owners[g] for g in gs}) for gs in pillars.values()]
            ref=membership(pillars)
            merged=sum(len({ref[v] for v in gs if v in ref})>1 for gs in calls.values())
            scores[label]=score
            r=score["counts"]
            results.append(dict(mode=mode,arm=label,**score["metrics"],**r,genes=len(universe),
                           groups=len(calls),singletons=sum(len(g)==1 for g in calls.values()),
                           pillars=len(pillars),known=len(known),possible=len(truth),
                           exact=score["exact_reference_groups"],fragmented=sum(n>1 for n in pieces),
                           cross_pillar_groups=merged,fnr=r["fn"]/len(truth),
                           fpr=r["fp"]/(len(known)*(len(known)-1)/2-len(truth))))
        diffs=dict(mode=mode,**change(truth,observed["control"],observed["recovery"]))
        for k in ("precision","recall","f1"):
            diffs["d_"+k]=results[1][k]-results[0][k]
        boot=paired_bootstrap(scores,baseline="control",replicates=20000,seed=61125)
        for k,v in boot["comparisons"]["recovery"].items():
            if abs(v["difference_percentage_points"]/100-diffs["d_"+k])>1e-14:
                raise ValueError("Bootstrap point estimate mismatch")
            diffs["lower_"+k],diffs["upper_"+k]=[x/100 for x in v["paired_95_percent_ci"]]
        write(dest/(mode+"_bootstrap.json"),boot)
        write(dest/(mode+"_pillars.json"),scores)
        print(mode,diffs,flush=True)
        return results,diffs


def run(dest,seq,phy):
    clock={}
    with timed(clock,"reference"):
        receipt,_,_,_,pillars,universe=ygob.preflight(ARCHIVE)
        historical=read(ARCHIVE/"benchmark_tools/results/ygob_frozen_results_20260916.json")
        table(dest/"context.tsv",[dict(arm=key,**r["metrics"],**r["counts"])
                                 for key,r in historical["scores"].items()])
    data,paired=[],[]
    for mode,folder in (("seq",seq),("phy",phy)):
        results,diffs=analyze(mode,REC/"confirmation"/folder,receipt,pillars,universe,dest,clock)
        data.extend(results)
        paired.append(diffs)
    table(dest/"scores.tsv",data)
    table(dest/"paired.tsv",paired)
    write(dest/"verified.json",dict(dataset="ygob",clock=clock,job=os.environ["SLURM_JOB_ID"],
        code=digest(__file__),interpretation=receipt["interpretation"],
        files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("name")
    p.add_argument("--seq",default="R141-ygob-seq")
    p.add_argument("--phy",default="R140-ygob-phy")
    args=p.parse_args()
    dest=REC/"results"/args.name
    dest.mkdir(parents=True)
    run(dest,args.seq,args.phy)
