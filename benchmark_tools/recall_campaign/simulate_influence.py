"""R575,579. Exposed histories only; selected global perturbation rules, no tuning."""
from collections import defaultdict
from statistics import mean
import os
import sys
import time

import numpy as np

import simulate_spaced as old
import rescue_search as rescue
import screen_prior as cheap
from common import HERE,REC,WORKING,digest,read,write,timed,task_cpus
from panel import rows
from report import table

prior,ti,trial = cheap.prior,cheap.ti,old.trial
RATE = ("precision","recall","f1")


def bind():
    library = REC/"rank1.so"
    recorded = read(REC/"results/R008-qfo/manifest.json")
    if (digest(library)!=recorded["lib"] or digest(HERE/"rescue_rank.c")!=recorded["c"]
            or digest(rescue.__file__)!=recorded["code"]):
        raise ValueError("Different rank-one implementation")
    return rescue.bind(library)


def rank1(root,ids,fn,threads):
    targets = [rescue.SpeciesSequences.from_fasta(p,p.name) for p in sorted((root/"input").iterdir())]
    db = rescue.stack(targets)
    query = np.array([ids[k] for k in db.ids],np.int32)
    if not np.array_equal(np.sort(query),np.arange(len(ids))):
        raise ValueError("Gene names changed")
    batches = []
    count = 0
    for target in targets:
        t = np.array([ids[k] for k in target.ids],np.int32)
        index = rescue.en.prepare_kmer_index(target,k=4,use_reduced_alphabet=False)
        data = rescue.select(fn,db,target,index,1,threads)
        q,k,rank,score,total = rescue.evaluate(db,target,data,threads)
        if np.any(rank):
            raise ValueError("Unexpected rank")
        norm = score / np.sqrt(db.lengths[q].astype(np.float64)*target.lengths[k])
        batches.append((query[q],t[k],norm))
        count += total
    return tuple(np.concatenate(v) for v in zip(*batches,strict=True)),count


def signals(domain,root,pre,sp,lengths,h,fn):
    names,tax,x,y,s=trial.load_accuracy_checkpoint(root/"out"/WORKING/"high_sensitivity_checkpoint")
    if not np.array_equal(sp,tax):
        raise ValueError("Different taxon assignments")
    ids = {k:i for i,k in enumerate(names)}
    initial = tuple(np.asarray(v) for v in (x,y,s))
    cost = dict(search_wall=0.,search_cpu=0.,tested=0,novel=0)
    if domain=="primary":
        return initial,initial,cost
    start,cpu = time.monotonic(),time.process_time()
    if domain=="rank1":
        extra,count = rank1(root,ids,fn,task_cpus())
    elif domain=="targeted":
        inputs = root/"input"
        store = trial.SequenceStore.from_fasta_directory(inputs,sorted(f.name for f in inputs.iterdir()))
        genes,masks = trial.rec.representatives(pre,sp,lengths)
        extra,count = trial.mt.search(store,ids,sp,genes,masks,"BLOSUM62",1e-4,task_cpus())
        if any(not np.array_equal(a,b) for a,b in zip(h,trial.rec.evidence.leaders(sp,initial,extra),strict=True)):
            raise ValueError("Different targeted leaders")
    else:
        raise ValueError("Unexpected method")
    new = old.nonredundant(len(sp),initial,extra)
    cost.update(search_wall=time.monotonic()-start,search_cpu=time.process_time()-cpu,
                tested=count,novel=len(new[0]))
    return initial,prior.combined(initial,new),cost


def infer(code,mode,sp,g,primary,can,initial,hits):
    domain,action,comparison,kind = code.split(".")
    before,_ = prior.rebuild(mode,sp,primary,can,g,initial)
    data = before if domain=="primary" else prior.rebuild(mode,sp,primary,can,g,hits)[0]
    if not len(data["x"]):
        return g
    variants,_ = prior.influence(mode,data,before["owner"],sp,domain)
    name = action+"."+comparison
    owner, = (v for _,guard,v in prior.si.variants(g,data,{name:variants[name]}) if guard==kind)
    return owner[g]


def case(stage,folder,row,policies,controls,fn):
    key = stage,row["condition"],int(row["seed"])
    root = folder/f"{key[1]}_{key[2]}"/"seq"
    pre,arms,sp,lengths,h,truth = trial.simulated(row,stage,folder)
    for mode,code in policies.items():
        if mode not in arms:
            continue
        primary,can,_,native = arms[mode]
        plan = trial.rec.RecoveryPlan.prepare(sp,pre,can,lengths,h,phylogenetic=mode=="phy")
        combined,_ = plan.recover(primary)
        if mode=="seq":
            g = ti.compact(trial.cores.separate_cores(combined,sp,h))
            calls = trial.closure(g,sp)
        else:
            g = ti.compact(combined)
            calls = np.sort(np.r_[native,ti.extra_pairs(len(g),primary,g,sp,np.arange(len(g)))])
        baseline = trial.summary(calls,truth)
        original = controls.pop((*key,mode))
        if not all(int(original[f])==baseline[f] for f in ("tp","fp","fn")):
            raise ValueError("R133 baseline disagrees")
        initial,hits,cost = signals(code.split(".")[0],root,pre,sp,lengths,h,fn)
        start,cpu = time.monotonic(),time.process_time()
        new = infer(code,mode,sp,g,primary,can,initial,hits)
        cost.update(project_wall=time.monotonic()-start,project_cpu=time.process_time()-cpu)
        extra = ti.extra_pairs(len(g),g,new,sp,np.arange(len(g)))
        extra = extra[~ti.contains(calls,extra)]
        changed = np.sort(np.r_[calls,extra])
        if (not ti.stable(new,g).all() or (mode=="seq" and
                not np.array_equal(trial.closure(new,sp),changed))):
            raise ValueError("Projection altered previous calls")
        added = int(ti.contains(truth,extra).sum())
        result = trial.summary(changed,truth)
        if result["tp"]-baseline["tp"]!=added or result["fp"]-baseline["fp"]!=len(extra)-added:
            raise ValueError("Invalid contribution")
        yield dict(stage=stage,condition=key[1],seed=key[2],mode=mode,policy=code,
             added_tp=added,added_fp=len(extra)-added,lost_tp=0,removed_fp=0,**result,
             **{"d_"+k:result[k]-baseline[k] for k in RATE},**cost)


def strata(records):
    groups = defaultdict(list)
    seen = set()
    for v in records:
        key = v["mode"],v["stage"],v["condition"],v["policy"]
        mark = (*key,v["seed"])
        if mark in seen:
            raise ValueError("Duplicate histories")
        seen.add(mark)
        groups[key].append(v)
    for (mode,stage,condition,rule),items in sorted(groups.items()):
        x = {"d_"+k:mean(v["d_"+k] for v in items) for k in RATE}
        worst = min(v["d_f1"] for v in items)
        tp,fp = (sum(v[k] for v in items) for k in ("added_tp","added_fp"))
        yield dict(mode=mode,stage=stage,condition=condition,policy=rule,cases=len(items),
                active=sum(v["added_tp"]+v["added_fp"]>0 for v in items),added_tp=tp,added_fp=fp,
                marginal=tp/(tp+fp) if tp+fp else None,declines=sum(v["d_precision"]<0 for v in items),
                passed=min(x.values())>=0 and worst>=-.005,worst_f1=worst,**x)


def locked(source):
    if source=="rank1":
        winner = cheap.select(rows(HERE/"R573_screen.tsv"))
        if winner!="drop.primary.all":
            raise ValueError("Unexpected selected intervention")
        return {"seq":"rank1."+winner}
    if source!="cheap":
        raise ValueError("Unknown exposure")
    policies = {}
    for label,mode in (("R577","seq"),("R578","phy")):
        selected = cheap.select(rows(HERE/(label+"_screen.tsv")))
        if selected:
            policies[mode] = selected
    if not policies:
        raise ValueError("No qualifying inexpensive intervention")
    return policies


def run(dest,source):
    ti.validate()
    policies = locked(source)
    fn = bind() if source=="rank1" else None
    prior_folder = REC/"results/R133-dev"
    table_in = prior_folder/"scores.tsv"
    if digest(table_in)!=read(prior_folder/"verified.json")["files"]["scores.tsv"]:
        raise ValueError("Changed simulation signatures")
    baseline = {(r["stage"],r["condition"],int(r["seed"]),r["mode"]):r for r in rows(table_in)
                if r["mode"] in policies and r["experiment"]==old.baseline(r["mode"])}
    expected = sum({"seq":105,"phy":98}[k] for k in policies)
    if len(baseline)!=expected:
        raise ValueError("History count")
    dest.mkdir()
    output,clock = [],{}
    for stage,folder,row in trial.sim_cases():
        if stage not in ("dev","validation"):
            raise ValueError("Not a development panel")
        with timed(clock,f"{stage}_{row['condition']}_{row['seed']}"):
            output.extend(case(stage,folder,row,policies,baseline,fn))
    if baseline or len(clock)!=105 or len(output)!=expected:
        raise ValueError("Incomplete exposed sample")
    table(dest/"cases.tsv",output)
    table(dest/"strata.tsv",list(strata(output)))
    ti.validate()
    write(dest/"verified.json",dict(dataset="dev",clock=clock,job=os.environ["SLURM_JOB_ID"],
         policies=policies,control=digest(table_in),code=digest(__file__),
         methods={m.__name__:digest(m.__file__) for m in (ti,prior,prior.pi,prior.pi.pg,prior.si,old,rescue)},
         files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1],sys.argv[2])
