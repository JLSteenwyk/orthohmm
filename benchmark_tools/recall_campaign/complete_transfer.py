"""R316. One locked split-and-join candidate on paired, previously unseen material."""
import os
import sys
import numpy as np

import complete_panel as panel
from complete_stress import CANDIDATE,evaluate,validate,eligible,old
from common import REC,WORKING,digest,labels,read_groups,task_cpus,timed,write,equivalent
from report import table
from spaced_review import counts,partition

ARMS = {"bridge":"bridge_unsplit",CANDIDATE:CANDIDATE}


def verify(pred,target,reference):
    for key,value in counts(pred,target).items():
        if abs(float(reference[key])-value)>1e-14:
            raise ValueError("Independent pair mismatch: "+key)


def readback(path,root,truth,ctl,results):
    cp = root/"out"/WORKING/"high_sensitivity_checkpoint"
    ids = {v:i for i,v in enumerate((cp/"gene_names.txt").read_text().splitlines())}
    sp = np.load(cp/"gene_to_species.npy")
    g = labels(read_groups(root/"out/orthohmm_orthogroups.txt",ids,named=True),len(ids))
    target = {tuple(sorted((ids[a],ids[b]))) for a,b in truth["ortholog_pairs"]}
    if len(target)!=truth["ortholog_pair_count"] or len(ids)!=len(sp):
        raise ValueError("Invalid input")
    base = partition(g,sp)
    verify(base,target,ctl)
    if len(results)!=len(ARMS) or {r["experiment"] for r in results}!=set(ARMS):
        raise ValueError("Incomplete paired comparisons")
    with np.load(path) as item:
        if not equivalent(g,item["base_unsplit"]):
            raise ValueError("Not the production control")
        bridge = partition(item[ARMS["bridge"]],sp)
        for r in results:
            calls = partition(item[ARMS[r["experiment"]]],sp)
            if not base<=bridge or not calls<=bridge or not bridge-base<=calls:
                raise ValueError("Incorrect scope of splits")
            verify(calls,target,r)
            add,drop = calls-base,base-calls
            for k,v in dict(added_tp=add&target,added_fp=add-target,
                            lost_tp=drop&target,removed_fp=drop-target).items():
                if int(r[k])!=len(v):
                    raise ValueError("Changed pair accounting")


def overlay(root,dest,prepared,control):
    dest.mkdir()
    work = root/"out"/WORKING
    names,sp,*hits = old.trial.load_accuracy_checkpoint(work/"high_sensitivity_checkpoint")
    sp = np.asarray(sp,np.int32)
    ids = {x:i for i,x in enumerate(names)}
    if len(ids)!=len(names) or not np.array_equal(np.unique(sp),np.arange(len(prepared[2]))):
        raise ValueError("Invalid checkpoint")
    (dest/"out"/WORKING).mkdir(parents=True)
    (dest/"metrics.json").symlink_to(root/"metrics.json")
    (dest/"out"/WORKING/"orthohmm_edges.txt").symlink_to(work/"orthohmm_edges.txt")
    raw,seq = old.primary(dest,names,sp,hits)
    g = labels(read_groups(root/"out/orthohmm_orthogroups.txt",ids,named=True),len(ids))
    # The control is regenerated and cross-checked within evaluate, independently
    # of pair readback. Predictions consume sequence evidence, not reference calls.
    results,plans = evaluate(root,raw,seq,g,prepared,control)
    path = dest/"placements.npz"
    np.savez_compressed(path,pre=raw,seq=seq,**{k:v for k,(v,_) in plans.items()})
    readback(path,root,prepared[1],control,results)
    return results,digest(path)


def shard(index,sha):
    if task_cpus()!=4 or index not in range(4) or CANDIDATE!=panel.CHOICE:
        raise ValueError("Unexpected resources or rule")
    eligible()
    cpus = old.sim_cli.sim.pin_cores(4)
    cases = panel.checked(sha)
    # Stagger divergence across shards so each job receives five cases.
    subset = [row for j,row in enumerate(cases) if (j//2+j%2*2)%4==index]
    if len(subset)!=5:
        raise ValueError("Incomplete shard")
    build = validate()
    dest = REC/f"results/R316-p{index}"
    dest.mkdir()
    inputs = dict(job=os.environ["SLURM_JOB_ID"],source=digest(__file__),binding=sha,
                  index=index,cpus=cpus,lib=digest(REC/"spaced1.so"),choice=CANDIDATE)
    write(dest/"inputs.json",inputs)
    attempts,scores,clock = [],[],{}
    for item in subset:
        prepared = old.sim_cli.case_inputs(item,panel.ROOT.name)
        name = prepared[0]
        root = dest/name
        with timed(clock,"control_"+name):
            ctl = old.sim_cli.run_arm(root,"seq",prepared,build)
        with timed(clock,"replay_"+name):
            results,sha256 = overlay(root,dest/("overlay_"+name),prepared,ctl)
        header = dict(condition=item["condition"],seed=item["seed"])
        attempts.append(dict(**header,**ctl,projection=sha256,audit=digest(root/"audit.json")))
        scores.extend(dict(**header,**row) for row in results)
    table(dest/"attempts.tsv",attempts)
    table(dest/"scores.tsv",scores)
    if panel.checked(sha)!=cases or validate()!=build or digest(REC/"spaced1.so")!=inputs["lib"]:
        raise ValueError("Input or software changed")
    write(dest/"verified.json",dict(dataset=f"p{index}",job=inputs["job"],clock=clock,
          files={p.name:digest(p) for p in dest.iterdir() if p.is_file()}))


def replay():
    from common import HERE
    from complete_stress import SHA
    from panel import rows
    validate()
    eligible()
    cases = old.checked(SHA)
    known = {(r["condition"],int(r["seed"]),r["experiment"]):r for r in rows(HERE/"R315_scores.tsv")}
    if len(known)!=40:
        raise ValueError("Incomplete prior")
    dest = REC/"results/R316p-pilot"
    dest.mkdir()
    clock,checks = {},[]
    for index in range(4):
        root = REC/f"results/R265-p{index}"
        for item,control in zip(cases[index::4],rows(root/"attempts.tsv"),strict=True):
            name = item["parent"]
            if control["case"]!=name or digest(root/name/"audit.json")!=control["audit"]:
                raise ValueError("Incorrect replay control")
            with timed(clock,name):
                inp = old.sim_cli.case_inputs(item,old.ROOT.name)
                results,sha = overlay(root/name,dest/name,inp,control)
                with np.load(root/("overlay_"+name)/"projection.npz") as prev,\
                        np.load(dest/name/"placements.npz") as curr:
                    if not equivalent(prev["bridge"],curr[ARMS["bridge"]]):
                        raise ValueError("Changed merged groups")
                    _,plans = evaluate(root/name,prev["pre"],prev["primary"],prev["control"],
                                          inp,control,bridge=prev["bridge"])
                    for key in ARMS.values():
                        if not equivalent(plans[key][0],curr[key]):
                            raise ValueError("Changed exact partitions")
                    for key,v in (("pre","pre"),("seq","primary"),("base_unsplit","control")):
                        if not equivalent(curr[key],prev[v]):
                            raise ValueError("Changed intermediate")
            for r in results:
                old_row = known.pop((item["condition"],item["seed"],r["experiment"]))
                if any(int(old_row[k])!=r[k] for k in ("tp","fp","fn","added_tp","added_fp",
                                                       "lost_tp","removed_fp","joins","splits")):
                    raise ValueError("Changed replay")
                checks.append(dict(case=name,experiment=r["experiment"],projection=sha))
    if known:
        raise ValueError("Incomplete replay")
    table(dest/"checks.tsv",checks)
    write(dest/"verified.json",dict(dataset="pilot",job=os.environ["SLURM_JOB_ID"],clock=clock,
          source=digest(__file__),files={"checks.tsv":digest(dest/"checks.tsv")}))


if __name__=="__main__":
    if sys.argv[1]=="pilot":
        replay()
    else:
        shard(int(sys.argv[1]),sys.argv[2])
