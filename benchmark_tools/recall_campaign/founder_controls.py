"""R465. Fresh paired Phy controls and the locked A+L projection, not runtime trials."""
import os
import sys
from unittest.mock import patch

import founder_panel as design
from common import BUILD,SPEED,REC,PIN,digest,read,timed,write,task_cpus
from fragment_runs import audit
from partial_review import source
from report import table
from stress_cli import classify_failure,validate

selected = design.selected
study = selected.controls
cli = study.sim_cli
panel = design.panel


def builds():
    base = SPEED/"head35/panel/freeze.json"
    if digest(base)!=PIN["panel_sha256"] or cli.identity(BUILD)!=read(base)["identity"]["builds"]["new"]:
        raise ValueError("Canonical production build changed")
    return {"control":BUILD,"phy":validate()}


def inputs(size,i):
    label = f"x{size}p{i}"
    base = REC/f"results/R464-{label}"
    stamp = source(base)
    seed = design.SEEDS[size][i]
    place = panel.ROOT/str(seed)
    records = stamp["cases"]
    if (stamp["design"]!=design.ready() or stamp["dataset"]!=label or stamp["model"]!="WAG" or
            [x["condition"] for x in records]!=list(panel.RATES)):
        raise ValueError("Unverified panel")
    for row in records:
        if (row["seed"]!=seed or row["taxa"]!=size or row["history"]!=digest(place/"histories.json") or
                row["tree"]!=digest(place/"species.nwk") or row["truth_sha256"]!=digest(row["truth"]) or
                row["parent"]!=f"{row['condition']}_{seed}"):
            raise ValueError("Wrong simulation")
    study.study.paired(*(read(r["truth"]) for r in records))
    return records,digest(base/"verified.json")


def validate_pair(control,recovery):
    if control["hits"]!=recovery["hits"] or control["status"]!=recovery["status"]:
        raise ValueError("Inconsistent HMM checkpoint or marker eligibility")


def exercise(dest,item,build,order,tree_rows,clock):
    prepared = cli.case_inputs(item,"bursts")
    name = item["parent"]
    tag = selected.prev.predecessor.previous.audit.tag(item)
    path = dest/name
    path.mkdir()
    results,proofs,attempts = {},{},[]
    for arm in order:
        folder = path/arm
        fallback = cli.sim.failure
        with timed(clock,name+"_"+arm),patch.object(cli.sim,"failure",
                lambda code,log:classify_failure(code,log,fallback)):
            result = cli.run_arm(folder,"phy",prepared,build[arm])
        write(folder/"status.json",result)
        results[arm] = result
        proofs[arm],_ = audit(folder,"phy",result,prepared)
        control = read(folder/"command.json")
        if (("--family_recovery" in control["cmd"])!=(arm=="phy") or control["build"]!=str(build[arm])):
            raise ValueError("Unexpected command")
        attempts.append(dict(taxa=item["taxa"],arm=arm,condition=item["condition"],seed=item["seed"],
                         **result,sha=digest(folder/"status.json"),command=proofs[arm]["command"],
                         log=proofs[arm]["log"]))
    validate_pair(proofs["control"],proofs["phy"])
    current = results["phy"]
    card = dict(**tag,status=current["status"])
    scores = []
    if current["status"]=="complete":
        root = path/"phy"
        base = dest/"trees"/name
        with timed(clock,name+"_trees"):
            study.prepare(root,base,tree_rows)
        with timed(clock,name+"_decision"):
            out = selected.predict(root,base,path/"treatment")
            card.update(out[-1])
            scores.extend(dict(**tag,**r) for r in selected.prev.trial.previous.score(out,item,current))
    return attempts,proofs,card,scores


def run(dest,size,i):
    if task_cpus()!=4:
        raise ValueError("Four physical cores expected")
    cores = cli.sim.pin_cores(4)
    build = builds()
    records,stamp = inputs(size,i)
    dest.mkdir()
    trials,trees,attempts,scores = [],[],[],[]
    proofs,clock = {},{}
    for j,item in enumerate(records):
        order = ("control","phy") if (i+j)%2==0 else ("phy","control")
        runs,check,card,assessment = exercise(dest,item,build,order,trees,clock)
        trials.extend(runs)
        proofs[item["parent"]] = check
        attempts.append(card)
        scores.extend(assessment)
    if (records,stamp)!=inputs(size,i) or builds()!=build:
        raise ValueError("Upstream change")
    table(dest/"controls.tsv",trials)
    table(dest/"attempts.tsv",attempts)
    if scores:
        table(dest/"scores.tsv",scores)
    files = {str(f.relative_to(dest)):digest(f) for f in dest.rglob("*") if f.is_file()
             and not f.is_symlink() and (len(f.relative_to(dest).parts)==1 or f.name in (
             "calls.npz","projection.npz","records.json","status.json","tree_counts.json","audit.json"))}
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],clock=clock,dataset=f"x{size}p{i}",
          cores=cores,code=digest(__file__),source=stamp,proofs=proofs,lock=selected.lock(),files=files))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1],int(sys.argv[2]),int(sys.argv[3]))
