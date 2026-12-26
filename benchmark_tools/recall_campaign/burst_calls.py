"""R371. Matched R138 controls and one conditional R351 context overlay."""
import os
import sys
from unittest.mock import patch

import context_transfer as decision
import burst_panel as panel
from common import HERE,REC,digest,read,task_cpus,timed,write
from partial_review import source
from report import table
from stress_cli import validate,classify_failure
import sim_cli


def check(taxa,i):
    folder = REC/f"results/R370-x{taxa}p{i}"
    data = source(folder)
    cases = data["cases"]
    if (data["driver"]!=digest(panel.__file__) or data["policy"]!=digest(HERE/"R351_screen.tsv") or
        [r["condition"] for r in cases]!=list(panel.RATES) or len(cases)!=2):
        raise ValueError("Wrong generation")
    seed = panel.SEEDS[taxa][i]
    origin = panel.ROOT/str(seed)
    for row in cases:
        name = f"{row['condition']}_{seed}"
        if (row["seed"]!=seed or row["parent"]!=name or row["taxa"]!=taxa or
            row["history"]!=digest(origin/"histories.json") or row["tree"]!=digest(origin/"species.nwk")
            or row["truth_sha256"]!=digest(row["truth"])):
            raise ValueError("Input identity")
    paired(*(read(r["truth"]) for r in cases))
    return cases


def paired(a,b):
    fields = ("families","ortholog_pairs","species","extant_genes","species_tree","chronology")
    if any(a[k]!=b[k] for k in fields):
        raise ValueError("Different copy histories")
    before,after = [{p["path"]:p["sha256"] for p in v["prepared_inputs"]} for v in (a,b)]
    if not before or set(before)!=set(after) or any(before[k]==after[k] for k in before):
        raise ValueError("Unpaired inputs")


def launch(root,item,build,clock):
    prepared = sim_cli.case_inputs(item,"bursts")
    key = item["parent"]
    tag = dict(taxa=item["taxa"],condition=item["condition"],seed=item["seed"])
    trials = []
    root.mkdir()
    results = []
    fallback = sim_cli.sim.failure
    for mode in ("seq","phy"):
        path = root/mode
        with timed(clock,mode+"_"+key),patch.object(sim_cli.sim,"failure",
                lambda code,log:classify_failure(code,log,fallback)):
            control = sim_cli.run_arm(path,mode,prepared,build)
            write(path/"status.json",control)
            trials.append(dict(**tag,**control,log=digest(path/"native.log"),output=digest(path/"status.json")))
    if control["status"]=="complete":
        with timed(clock,"context_"+key):
            output = decision.project(root/"phy",root/"overlay")
            results.extend(dict(**tag,**row) for row in decision.score(output,item,control))
    return trials,results


def run(dest,taxa,i):
    if task_cpus()!=4:
        raise ValueError("Require 4 cores")
    cpus = sim_cli.sim.pin_cores(4)
    policy = decision.lock()
    build = validate()
    cases = check(taxa,i)
    dest.mkdir()
    meta = dict(dataset=f"x{taxa}p{i}",job=os.environ["SLURM_JOB_ID"],cores=cpus,source=digest(__file__),
          policy=policy,generation=digest(REC/f"results/R370-x{taxa}p{i}/verified.json"))
    write(dest/"inputs.json",meta)
    clock,attempts,scores = {},[],[]
    for item in cases:
        trials,results = launch(dest/item["parent"],item,build,clock)
        attempts.extend(trials)
        scores.extend(results)
    if (build!=validate() or policy!=decision.lock() or cases!=check(taxa,i)
        or len(scores)!=2*sum(r["mode"]=="phy" and r["status"]=="complete" for r in attempts)):
        raise ValueError("Incomplete results")
    table(dest/"attempts.tsv",attempts)
    if scores:
        table(dest/"scores.tsv",scores)
    write(dest/"verified.json",dict(**meta,clock=clock,
          files={p.name:digest(p) for p in dest.iterdir() if p.is_file()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1],int(sys.argv[2]),int(sys.argv[3]))
