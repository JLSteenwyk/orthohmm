"""R607. Locked global Seq policy, no selection on any simulation."""
import os
import sys
import time

import numpy as np
import relay_search as search
import relay_screen as rules
import simulate_influence as si
from common import REC, HERE, WORKING, digest, read, task_cpus, timed, write
from panel import rows
from report import table

trial,ti,rg = si.trial,si.ti,rules.rg
CODE = "mutual.boost.only.reciprocal.new"


def select(records,scores):
    valid = []
    for item in records:
        code = item["experiment"]
        output = [r for r in scores if r["experiment"]==code]
        if len({r["endpoint"] for r in output})!=5 or len(output)!=5:
            raise ValueError("Incomplete ablations")
        benefit = sum(float(r["vs_no_relay_f1"]) for r in output)/5.
        if item["advance"]=="True" and benefit>=.002:
            valid.append((-float(item["mean_F1"]),code))
    return min(valid)[1] if valid else None


def lock():
    stamp = {}
    for label,expected in (("R601",CODE),("R602",None)):
        for ds in ("ob","three","qfo"):
            folder,stamp[label+ds] = rg.rc.prior(label,ds)
            receipt = read(folder/"verified.json")
            if (receipt["code"]!=digest(rules.__file__) or
                receipt["parent"]!=digest(REC/f"results/R600-{ds}/verified.json")):
                raise ValueError("Stale projections")
        screen = HERE/(label+"_screen.tsv")
        records = list(rows(screen))
        scores = list(rows(HERE/(label+"_scores.tsv")))
        if len(records)!=48 or select(records,scores)!=expected:
            raise ValueError("Different registered candidate")
        stamp[label] = digest(screen)
    return stamp


def pack(root,sp,lengths):
    names,tax,*_ = trial.load_accuracy_checkpoint(root/"out"/WORKING/"high_sensitivity_checkpoint")
    if not np.array_equal(tax,sp):
        raise ValueError("Species order")
    ids = {gene:i for i,gene in enumerate(names)}
    parts = [si.rescue.SpeciesSequences.from_fasta(f,f.name) for f in sorted((root/"input").iterdir())]
    db = si.rescue.stack(parts)
    order = np.argsort([ids[g] for g in db.ids])
    if not np.array_equal(lengths,db.lengths[order]) or [db.ids[i] for i in order]!=list(names):
        raise ValueError("Different genes")
    db.ids = names
    db.lengths = db.lengths[order]
    db.offsets = db.offsets[order]
    return db


def additional(db,sp,initial,hits):
    n = len(sp)
    sym = search.rc.graph(*initial,n)
    x,y,ranks = search.nominations(sp,sym)
    keys,r = search.unique(n,x,y,ranks)
    zero = (np.empty(0,np.int32),np.empty(0,np.int32),np.empty(0))
    if not len(keys):
        return zero,0
    e = search.vs.rescore(db,sp,keys,task_cpus())
    keep = rg.replay.choose(dict(**e,undirected=keys,ranks=r),n,"mutual")
    p,q = np.divmod(e["keys"][keep],n)
    extra = p.astype(np.int32),q.astype(np.int32),e["score"][keep]
    return si.old.nonredundant(n,hits,extra),len(e["keys"])


def infer(g,sp,primary,can,hits,addition):
    if not len(addition[0]):
        return g
    union = si.prior.combined(hits,addition)
    votes,_ = si.prior.rebuild("seq",sp,primary,can,g,union)
    votes["novel"] = rg.novelty(len(sp),addition,votes)
    if not votes["novel"].any():
        return g
    variants,_ = si.prior.influence("seq",votes,votes["owner"],sp,"primary")
    model, = (owner for _,guard,owner in si.prior.si.variants(g,votes,{"boost.only":variants["boost.only"]})
              if guard=="reciprocal")
    return rules.require_new(g,votes,model)[g]


def predict(root,g,sp,lengths,h,primary,can):
    initial,hits,cost = si.signals("targeted",root,primary,sp,lengths,h,None)
    db = pack(root,sp,lengths)
    t,u = time.monotonic(),time.process_time()
    addon,tested = additional(db,sp,initial,hits)
    wall,cpu = time.monotonic(),time.process_time()
    new = infer(g,sp,primary,can,hits,addon)
    if not ti.stable(new,g).all():
        raise ValueError("Lost prior relations")
    return new,dict(**cost,relay_tested=tested,relay_novel=len(addon[0]),relay_wall=wall-t,
                    relay_cpu=cpu-u,projection_wall=time.monotonic()-wall,
                    projection_cpu=time.process_time()-cpu)


def case(stage,folder,row,baseline):
    key = stage,row["condition"],int(row["seed"])
    root = folder/f"{key[1]}_{key[2]}"/"seq"
    pre,arms,sp,lengths,h,truth = trial.simulated(row,stage,folder)
    primary,can,_,_ = arms["seq"]
    if not np.array_equal(pre,primary):
        raise ValueError("Different search anchors")
    plan = trial.rec.RecoveryPlan.prepare(sp,pre,can,lengths,h,phylogenetic=False)
    combined,_ = plan.recover(primary)
    g = ti.compact(trial.cores.separate_cores(combined,sp,h))
    calls = trial.closure(g,sp)
    before = trial.summary(calls,truth)
    expected = baseline.pop(key)
    if any(int(expected[k])!=before[k] for k in ("tp","fp","fn")):
        raise ValueError("Changed R133 control")
    new,stats = predict(root,g,sp,lengths,h,primary,can)
    extra = ti.extra_pairs(len(g),g,new,sp,np.arange(len(g)))
    changed = np.sort(np.r_[calls,extra])
    if not np.array_equal(trial.closure(new,sp),changed):
        raise ValueError("Invalid composition")
    added = int(ti.contains(truth,extra).sum())
    result = trial.summary(changed,truth)
    if result["tp"]-before["tp"]!=added or result["fp"]-before["fp"]!=len(extra)-added:
        raise ValueError("Miscount")
    return dict(stage=stage,condition=key[1],seed=key[2],mode="seq",policy=CODE,
        added_tp=added,added_fp=len(extra)-added,lost_tp=0,removed_fp=0,**result,
        **{"d_"+k:result[k]-before[k] for k in si.RATE},**stats)


def run(dest):
    ti.validate()
    stamps = lock()
    path = REC/"results/R133-dev/scores.tsv"
    if digest(path)!=read(path.parent/"verified.json")["files"][path.name]:
        raise ValueError("Changed exposure control")
    baseline = {(r["stage"],r["condition"],int(r["seed"])):r for r in rows(path)
                if r["mode"]=="seq" and r["experiment"]==si.old.baseline("seq")}
    if len(baseline)!=105:
        raise ValueError("Missing exposure")
    dest.mkdir()
    clock,out = {},[]
    for stage,folder,row in trial.sim_cases():
        if stage not in ("dev","validation"):
            raise ValueError("Unexposed panel")
        with timed(clock,f"{stage}_{row['condition']}_{row['seed']}"):
            out.append(case(stage,folder,row,baseline))
    if baseline or len(out)!=105:
        raise ValueError("Incomplete exposure")
    table(dest/"cases.tsv",out)
    table(dest/"strata.tsv",list(si.strata(out)))
    ti.validate()
    write(dest/"verified.json",dict(dataset="dev",clock=clock,job=os.environ["SLURM_JOB_ID"],
        policy=CODE,stamps=stamps,control=digest(path),code=digest(__file__),
        methods={m.__name__:digest(m.__file__) for m in (rg,rules,si,search,rg.replay)},
        files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
