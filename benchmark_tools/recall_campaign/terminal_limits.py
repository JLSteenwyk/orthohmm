"""R344. Missed reference pairs remaining after each R340 opportunity constraint."""
import os
import sys

import numpy as np
from numba import set_num_threads
import defer_stress as audit
from common import REC,WORKING,digest,write,timed,task_cpus
from family_space import edge_keys
from panel import rows
from partial_review import source
from reference import contains,packed
from report import table
from scope import composition

method = audit.method


def limits(missed,g,sp,lengths,source_group,profile_length,query,offered,retained,qualified):
    n = len(g)
    a,b = np.divmod(missed,n)
    codes = edge_keys(g,a,b)
    left,right = np.divmod(codes,n)
    if np.any(left==right) or np.any(sp[a]==sp[b]):
        raise ValueError("Not missing standing cross-group calls")
    size,_,_,mask = composition(g,sp)
    active = ~np.any(mask[left]&mask[right],axis=1)
    mapped = np.zeros(len(size),np.int64)
    if np.any(profile_length<=0) or len(np.unique(source_group))!=len(source_group):
        raise ValueError("Profile index")
    mapped[source_group] = profile_length
    lengths_by_query = np.zeros((2,len(size)),np.int64)
    np.maximum.at(lengths_by_query[0],g[query],lengths[query])
    lengths_by_query[1] = lengths_by_query[0]
    np.minimum.at(lengths_by_query[1],g[query],lengths[query])
    if np.bincount(g[query]).max(initial=0)>2:
        raise ValueError("More than two representatives")
    ready = (mapped[left]>0)|(mapped[right]>0)
    candidate = np.zeros(len(left),bool)
    mismatch = np.zeros_like(candidate)
    for q,t in ((left,right),(right,left)):
        profile = mapped[t]
        for selected in lengths_by_query:
            x,y = np.minimum(selected[q],profile),np.maximum(selected[q],profile)
            candidate |= x>0
            mismatch |= (x>=24)&(3*x>=y)&(10*x<=9*y)
    possibilities = [active,ready,candidate,mismatch,contains(offered,codes),contains(retained,codes),
                     contains(qualified,codes)]
    total = int(len(missed))
    data = dict(missed=total)
    mask = np.ones(total,bool)
    for column,eligible in zip(("disjoint","model","representative","unequal_length",
                                 "nominated","retained","significant"),possibilities,strict=True):
        if column in ("nominated","retained","significant") and np.any(eligible&active&~mask):
            raise ValueError("Observed nominee outside opportunity")
        mask &= eligible
        data[column] = int(mask.sum())
    return data


def check(root,primary,g,row,study,prior,expected,cpu,clock):
    old = audit.old
    names,sp,*_ = old.trial.load_accuracy_checkpoint(root/"out"/WORKING/"high_sensitivity_checkpoint")
    sp = np.asarray(sp,np.int32)
    ids = {k:i for i,k in enumerate(names)}
    db = audit.data(names,root)
    with np.load(prior/(root.name+".npz")) as obj:
        if not audit.equivalent(g,obj["groups"]):
            raise ValueError("R341b active")
    g = method.panel.compact(g)
    _,edges = old.inputs(root,primary,sp,db.lengths)
    h = old.trial.rec.evidence.leaders(sp,*edges)
    # Serial profile creation avoids per-small-case process startup.
    library = method.panel.profiles(g,sp,db,1)
    z = library[0]
    estimates = method.model.candidates(g,sp,db,z,h)
    u,v,counts,details = method.predict(g,sp,h,db,cpu,clock,library)
    if (len(u) or len(v) or counts["nominated"]!=len(estimates["q"])
            or any(int(expected[k])!=v for k,v in counts.items())):
        raise ValueError("Unmatched R341b")
    # The reference enters after inference only.
    truth = old.sim_cli.case_inputs(row,study)[1]
    a,b = np.array([(ids[x],ids[y]) for x,y in truth["ortholog_pairs"]],np.int64).T
    missed = packed(a[g[a]!=g[b]],b[g[a]!=g[b]],len(g))
    if len(missed)!=int(expected["fn"]):
        raise ValueError("Truth coding")
    features = details[0]
    req = method.model.representatives(g,sp,db.lengths)
    possible = np.unique(packed(g[estimates["q"]],z["source"][estimates["p"]],len(g)))
    observed = packed(features["src"],features["target"],len(g))
    return limits(missed,g,sp,db.lengths,z["source"],z["length"],req,possible,
                  np.unique(observed),np.unique(observed[features["e"]<1e-4]))


def run(dest):
    cpu = task_cpus()
    set_num_threads(cpu)
    prior = REC/"results/R341b-stress"
    stamp = source(prior)
    if (stamp["driver"]!=digest(audit.__file__) or stamp["method"]!=digest(method.__file__)
            or stamp["build"]!=method.panel.verify()):
        raise ValueError("Upstream changed")
    reference = {(int(r["taxa"]),r["condition"],int(r["seed"])):r for r in rows(prior/"scores.tsv")}
    if len(reference)!=40:
        raise ValueError("Reference size")
    dest.mkdir()
    data,clock = [],{}
    for size,folder,ctl,primary,g,row,stage in audit.cohorts():
        with timed(clock,folder.name):
            expected = reference.pop((size,row["condition"],row["seed"]))
            observed = check(folder,primary,g,row,stage,prior,expected,cpu,{})
            data.append(dict(taxa=size,condition=row["condition"],seed=row["seed"],**observed))
    if reference:
        raise ValueError("Missing cases")
    table(dest/"limits.tsv",data)
    write(dest/"verified.json",dict(dataset="stress",job=os.environ["SLURM_JOB_ID"],clock=clock,
       method=digest(__file__),source=digest(prior/"verified.json"),files={"limits.tsv":digest(dest/"limits.tsv")}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
