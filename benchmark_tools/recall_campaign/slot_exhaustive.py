"""R335. Bypass prefiltering only for proposed taxon slots in small simulations."""
import os
import sys
import numpy as np

import path_challenge as study
from common import REC, digest, timed, task_cpus, write
from reference import contains, packed
from report import table

probe = study.probe


def targets(sp,keys):
    n = len(sp)
    tax = int(sp.max())+1
    x,y = np.divmod(keys,n)
    if np.any(sp[x]==sp[y]) or np.any(x>=y) or np.any(np.diff(keys)<=0):
        raise ValueError("Expected canonical unique interspecies proposals")
    q,t = np.divmod(np.unique(np.r_[x*tax+sp[y],y*tax+sp[x]]),tax)
    targets = np.argsort(sp,kind="stable")
    off = np.r_[0,np.cumsum(np.bincount(sp))]
    counts = np.diff(off)[t]
    starts = np.repeat(np.cumsum(counts)-counts,counts)
    ids = targets[np.repeat(off[t],counts)+np.arange(len(starts))-starts]
    queries = np.repeat(q,counts)
    if not np.array_equal(sp[ids],np.repeat(t,counts)):
        raise ValueError("Incomplete taxon traversal")
    all_pairs = np.unique(packed(queries,ids,n))
    if not np.all(contains(all_pairs,keys)):
        raise ValueError("Lost a proposed pair")
    return all_pairs,len(t),len(ids)


def plan(stage,folder,row):
    pre,arms,sp,lengths,h,_ = study.trial.simulated(row,stage,folder)
    if "phy" not in arms:
        return
    root = folder/f"{row['condition']}_{row['seed']}"/"seq"
    _,g,calls,items,hits = next(study.original.proposals(pre,{"phy":arms["phy"]},sp,lengths,h,root))
    base = dict(sp=sp,g=g,native=calls,primary=arms["phy"][0])
    for name,info,pairs in items:
        base[name] = np.sort(pairs)
    if len(items)!=3 or set(study.BASES)-base.keys():
        raise ValueError("Unrecognized matching")
    return base,hits,root,lengths


def search(base,hits,root,lengths,cpus):
    sp = base["sp"]
    proposals = np.unique(np.concatenate([base[k] for k in study.BASES]))
    extra,nslots,requested = targets(sp,proposals)
    if len(extra):
        db = study.original.sequences(root,lengths)
        z = probe.rescore(db,sp,extra,cpus)
    else:
        z = dict(keys=np.empty(0,np.int64),score=np.empty(0,float),evalue=np.empty(0,float))
    overlap = probe.verify_overlap(len(sp),z,hits)
    if len(z["keys"])!=2*len(extra) or not np.isfinite(z["score"]).all():
        raise ValueError("Incomplete HMM score vector")
    return z,dict(pairs=len(proposals),slots=nslots,requested=requested,scored=len(z["keys"]),
                  significant=int((z["evalue"]<1e-4).sum()),overlap=len(overlap))


def run(dest):
    probe.validate()
    if not probe.engine.is_c_available():
        raise ValueError("Requires the frozen CPU implementation")
    dest.mkdir()
    clock = {}
    inventory = []
    cpu = task_cpus()
    for stage,folder,row in study.trial.sim_cases():
        if stage not in study.COUNTS:
            raise ValueError("Wrong exposure")
        label = f"{stage}_{row['condition']}_{row['seed']}"
        data = dict(stage=stage,condition=row["condition"],seed=row["seed"])
        with timed(clock,label+"_prepare"):
            case = plan(stage,folder,row)
        if case is None:
            inventory.append(dict(**data,status="no_markers"))
            continue
        base,hits,root,lengths = case
        with timed(clock,label+"_score"):
            z,stats = search(base,hits,root,lengths,cpu)
        with timed(clock,label+"_store"):
            path = dest/(label+".npz")
            np.savez_compressed(path,**base,**z)
            inventory.append(dict(**data,status="ok",**stats,**clock[label+"_score"],
                                 bytes=path.stat().st_size,sha256=digest(path)))
    if len(inventory)!=105 or any(sum(r["status"]=="ok" and r["stage"]==stage for r in inventory)!=n
                                    for stage,n in study.COUNTS.items()):
        raise ValueError("Missing exposures")
    table(dest/"inventory.tsv",inventory)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset="exposed",cpu=cpu,
            code=digest(__file__),clock=clock,method=digest(probe.__file__),
            files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
