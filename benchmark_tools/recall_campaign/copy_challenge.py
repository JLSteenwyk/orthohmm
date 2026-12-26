"""R253. Fresh R138 controls and the independently locked R245p factorial."""
import argparse
import os
from unittest.mock import patch

import numpy as np

import copy_method as method
from copy_panel import ROOT,SEEDS,TAXA,lock,P,W
from common import HERE,REC,read,digest,timed,write,task_cpus
from report import table
from panel import rows
from stress_cli import validate,classify_failure
from combined_challenge import score as compare
import sim_cli

SHARDS = 4


def verified(sha):
    binding = ROOT/"target.json"
    manifest = ROOT/"verified.json"
    if digest(binding)!=sha or read(binding)!=dict(policy=lock(),W=W,P=P,order="WP",stage=ROOT.name,
          driver=digest(HERE/"stress_panel.py"),generator=digest(HERE/"copy_panel.py"),record=digest(manifest)):
        raise ValueError("Challenge lock changed")
    data = read(manifest)
    expected = {(k,c) for k in SEEDS for c in ("turnover","divergent_turnover")}
    if (len(data["datasets"])!=len(expected) or len(data["history"])!=len(SEEDS) or
            {(r["seed"],r["condition"]) for r in data["datasets"]}!=expected):
        raise ValueError("Not the 52-taxon challenge")
    return data["datasets"]


def evaluate(pred,prepared,control):
    names,ids,native,g,details,results = pred
    for label,(new,extra,counts) in results.items():
        metrics = dict(experiment=label,**details,**counts)
        updated = np.sort(np.r_[native,extra])
        frame = names,ids,native,updated,g,new,metrics
        yield from compare(frame,prepared,control)


def run(dest,index,sha):
    if task_cpus()!=4:
        raise ValueError("Require 4 physical cores")
    cores = sim_cli.sim.pin_cores(4)
    build = validate()
    data = verified(sha)
    dest.mkdir()
    write(dest/"inputs.json",dict(job=os.environ["SLURM_JOB_ID"],index=index,sha=sha,cpus=cores,
         cli=digest(sim_cli.__file__),source=digest(__file__),method=digest(method.__file__),
         replay=digest(HERE/"copy_replay.py"),score=digest(HERE/"combined_challenge.py")))
    clock,attempts,scores = {},[],[]
    fallback = sim_cli.sim.failure
    with patch.object(sim_cli.sim,"failure",lambda status,log:classify_failure(status,log,fallback)):
        for row in data[index::SHARDS]:
            item = dict(condition=row["condition"],seed=row["seed"])
            prepared = sim_cli.case_inputs(row,ROOT.name)
            root = dest/prepared[0]
            with timed(clock,"phy_"+prepared[0]):
                control = sim_cli.run_arm(root,"phy",prepared,build)
                attempt = dict(**item,**control)
                write(root/"status.json",attempt)
                attempts.append(attempt)
            print(prepared[0],control["status"],flush=True)
            if control["status"]!="complete":
                continue
            with timed(clock,"project_"+prepared[0]):
                pred = method.predict(root,TAXA)
            with timed(clock,"assess_"+prepared[0]):
                scores.extend(dict(**item,**r) for r in evaluate(pred,prepared,control))
    validate()
    verified(sha)
    table(dest/"attempts.tsv",attempts)
    if scores:
        table(dest/"scores.tsv",scores)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],clock=clock,dataset=f"p{index}",
            files={f.name:digest(f) for f in dest.iterdir() if f.is_file()}))


def preflight(dest):
    validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"check"):
        src = REC/"results/R215-p0"
        path = src/"scores.tsv"
        if digest(path)!=read(src/"verified.json")["files"][path.name]:
            raise ValueError("Exposed controls changed")
        key = "turnover_73261901"
        original = src/key
        label = next(r for r in rows(path) if r["condition"]=="turnover" and r["seed"]=="73261901")
        if digest(original/"projection.npz")!=label["projection"]:
            raise ValueError("Prior projection changed")
        old = np.load(original/"projection.npz")
        for item in ("input","out","metrics.json"):
            (dest/item).symlink_to(original/item)
    with timed(clock,"predict"):
        pred = method.predict(dest,16)
        calc = np.load(dest/"copy_projection.npz")
        for a,b in (("pre","previous"),("sequence","sequence"),("candidate","candidate"),
                    ("original","original"),("native","native")):
            if not np.array_equal(old[a],calc[b]):
                raise ValueError(("Independent control differs",a))
    if pred[4]["shattered"] or len(calc["W_pairs"]):
        raise ValueError("Unanticipated W activation")
    source = REC/"simulation/stress_combined/verified.json"
    if read(source.parent/"binding.json")["verified"]!=digest(source):
        raise ValueError("Unrelated preflight inputs")
    row = next(r for r in read(source)["datasets"] if r["condition"]=="turnover" and r["seed"]==73261901)
    prepared = sim_cli.case_inputs(row,"stress_combined")
    control = read(original/"status.json")
    table(dest/"scores.tsv",list(evaluate(pred,prepared,control)))
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],clock=clock,dataset="prior",
            source=digest(__file__),method=digest(method.__file__),
            files={f.name:digest(f) for f in dest.iterdir() if f.is_file()}))


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--preflight")
    p.add_argument("--run",default="R253")
    p.add_argument("--index",type=int,choices=range(SHARDS))
    p.add_argument("--sha")
    args = p.parse_args()
    if args.preflight:
        preflight(REC/"results"/(args.preflight+"-prior"))
    elif args.sha and args.index is not None:
        run(REC/f"results/{args.run}-p{args.index}",args.index,args.sha)
    else:
        p.error("Require --index and --sha")
