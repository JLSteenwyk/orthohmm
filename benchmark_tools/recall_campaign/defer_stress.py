"""R341. Locked R313 short-protein recovery on exposed, uncensored turnover inputs."""
import os
import sys
import numpy as np
from numba import set_num_threads

import defer_terminal as method
import complete_transfer as second
import complete_stress as first
from common import REC,WORKING,labels,read_groups,read,digest,write,timed,task_cpus,equivalent
from panel import rows
from partial_review import source
from report import table
from simulate_consensus import data
from stress_report import paired,CONDITIONS

old = first.old
LARGE = "e170b496a85687566a8f02e0bb024159b298e8c14ce6dda0fd285ad0391f995b"


def cohorts():
    for size,code,study,key in [(24,"R265",old,first.SHA),(40,"R316",second.panel,LARGE)]:
        expected = {r["parent"]:r for r in study.checked(key)}
        for block in range(4):
            base = REC/f"results/{code}-p{block}"
            stamp = source(base)
            setting = read(base/"inputs.json")
            if setting["binding"]!=key or setting["job"]!=stamp["job"]:
                raise ValueError("Changed control")
            for ctl in rows(base/"attempts.tsv"):
                row = expected.pop(ctl["case"])
                root = base/ctl["case"]
                overlay = base/("overlay_"+ctl["case"])
                if (int(ctl["seed"])!=row["seed"] or ctl["condition"]!=row["condition"] or
                    digest(root/"audit.json")!=ctl["audit"] or ctl["mode"]!="seq"):
                    raise ValueError("Bad case")
                if code=="R265":
                    location = overlay/"projection.npz"
                    if digest(location)!=read(overlay/"projection.json")["projection"]:
                        raise ValueError("Bad R265 projection")
                    primary,control = "primary","control"
                else:
                    location = overlay/"placements.npz"
                    if digest(location)!=ctl["projection"]:
                        raise ValueError("Bad R316 projection")
                    primary,control = "seq","base_unsplit"
                with np.load(location) as loaded:
                    yield size,root,ctl,loaded[primary],loaded[control],row,study.ROOT.name
        if expected:
            raise ValueError("Missed observations")


def observation(root,primary,known,cpu,clock):
    folder = root/"out"/WORKING/"high_sensitivity_checkpoint"
    names,sp,*_ = old.trial.load_accuracy_checkpoint(folder)
    sp = np.asarray(sp,np.int32)
    labels_by_name = {k:i for i,k in enumerate(names)}
    db = data(names,root)
    g = labels(read_groups(root/"out/orthohmm_orthogroups.txt",labels_by_name,named=True),len(names))
    if not equivalent(g,known) or len(labels_by_name)!=len(sp):
        raise ValueError("Wrong R138 partition")
    g = method.panel.compact(g)
    _,prior = old.inputs(root,primary,sp,db.lengths)
    h = old.trial.rec.evidence.leaders(sp,*prior)
    with timed(clock,"library"):
        library = method.panel.profiles(g,sp,db,cpu)
    u,v,counts,_ = method.predict(g,sp,h,db,cpu,clock,library)
    before = old.pairs(g,sp)
    new,extra = method.rules.apply(g,sp,before,u,v)
    predicted = old.pairs(new,sp)
    if not np.array_equal(predicted,np.sort(np.r_[before,extra])) or len(np.unique(extra))!=len(extra):
        raise ValueError("Not a strict closure extension")
    return labels_by_name,sp,before,predicted,counts,new


def measure(ctl,truth,ids,prior,after):
    target = np.array(sorted(min(ids[a],ids[b])*len(ids)+max(ids[a],ids[b])
                          for a,b in truth["ortholog_pairs"]),np.int64)
    base = old.trial.summary(prior,target)
    if (len(np.unique(target))!=truth["ortholog_pair_count"] or
        any(abs(float(ctl[k])-v)>1e-14 for k,v in base.items())):
        raise ValueError("Control differs")
    result = old.trial.summary(after,target)
    return dict(**result,**{"d_"+k:v-base[k] for k,v in result.items()})


def review(scores):
    records = []
    if len(scores)!=40:
        raise ValueError("Missing cases")
    for size in (24,40):
        cells = []
        for condition in CONDITIONS:
            subset = [r for r in scores if r["taxa"]==size and r["condition"]==condition]
            seeds = {int(r["seed"]) for r in subset}
            if len(seeds)!=10 or len(subset)!=10 or cells and cells[0]!=seeds:
                raise ValueError("Unpaired histories")
            cells.append(seeds)
            for row in paired(method.LABEL,condition,subset):
                k = "d_"+row["metric"]
                records.append(dict(taxa=size,active=sum(r["joins"]>0 for r in subset),
                    worst=min(r[k] for r in subset),**row))
    advance = min(r["delta"] for r in records)>=0 and sum(r["tp_added"] for r in records)>0
    return [dict(**r,advance=advance) for r in records]


def run(dest):
    if method.LABEL not in method.panel.eligible():
        raise ValueError("Not qualified")
    cpu = task_cpus()
    set_num_threads(cpu)
    method.panel.bank.worker_check = method.panel.verify
    method.panel.bank.check_spawn()
    build = method.panel.verify()
    dest.mkdir()
    clock,scores,stages = {},[],[]
    for size,folder,ctl,primary,control,row,cohort in cohorts():
        detail = {}
        tag = ctl["case"]
        with timed(clock,tag):
            ids,sp,before,after,counts,new = observation(folder,primary,control,cpu,detail)
            if len(np.unique(sp))!=size:
                raise ValueError("Wrong size")
            truth = old.sim_cli.case_inputs(row,cohort)[1]
            stats = measure(ctl,truth,ids,before,after)
            np.savez_compressed(dest/(tag+".npz"),groups=new)
            scores.append(dict(taxa=size,condition=row["condition"],seed=row["seed"],**counts,**stats))
            stages.extend(dict(case=tag,stage=k,**v) for k,v in detail.items())
    if build!=method.panel.verify() or len(clock)!=40:
        raise ValueError("Build or case mismatch")
    table(dest/"scores.tsv",scores)
    table(dest/"summary.tsv",review(scores))
    table(dest/"stages.tsv",stages)
    write(dest/"verified.json",dict(dataset="stress",job=os.environ["SLURM_JOB_ID"],clock=clock,
        method=digest(method.__file__),driver=digest(__file__),build=build,policy=method.LABEL,
        inputs=[first.SHA,LARGE],files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
