"""R267. Conditional diagnostic on R253 failures, changing only marker selection."""
import argparse
import os
import sys
from unittest.mock import patch

from partial_markers import REC,ROOT,HERE,TAXA,SHARDS,fingerprint,verified,validate
from copy_challenge import evaluate
from copy_method import predict
from common import PHY,WORKING,read,write,digest,task_cpus,timed
from stress_cli import classify_failure
from report import table
import sim_cli


def roster(folder,index,sha):
    meta = read(folder/"verified.json")
    before = REC/f"results/R253-p{index}"
    if (meta["sha"]!=sha or meta["code"]!=digest(HERE/"partial_markers.py")
            or meta["source"]!=digest(before/"verified.json")
            or any(digest(folder/name)!=stamp for name,stamp in meta["files"].items())):
        raise ValueError("Invalid markers")
    return {name:read(folder/(name+".json")) for name in meta["cases"]}


def adapt(original,path):
    def launch(*args):
        cmd = original(*args)
        if cmd[:3]!=[sys.executable,"-m","orthohmm"] or "--species_tree" in cmd:
            raise ValueError("Different launch command")
        return [sys.executable,str(HERE/"partial_child.py"),str(path),str(REC/"frozen01/orthohmm"),*cmd[3:]]
    return launch


def check_run(root,prior,options):
    settings = read(root/"metrics.json")["metadata"]
    if (not settings["family_recovery"] or settings["species_tree_mode"]!="infer"
            or settings["phylogeny"]!="reconcile" or settings["cpu_budget"]!=4):
        raise ValueError("Different recovery strategy")
    if fingerprint(root)!=options["search"] or fingerprint(prior)!=options["search"]:
        raise ValueError("Changed search")
    for file in ("phylogeny_candidate_superfamilies.txt","phylogeny_candidate_merges.json","orthohmm_edges.txt"):
        if digest(root/"out"/WORKING/file)!=digest(prior/"out"/WORKING/file):
            raise ValueError("Different graph or assignment")
    check = root/"out"/PHY/"species_tree_inference"/"checkpoint.json"
    if read(check)["selected_family_ids"]!=[f"Strict{i:05d}" for i in range(len(options["markers"]))]:
        raise ValueError("Different marker set")


def run(dest,index,sha):
    if task_cpus()!=4:
        raise ValueError("Require four CPUs")
    cores = sim_cli.sim.pin_cores(4)
    build = validate()
    candidates = verified(sha)[index::SHARDS]
    parent = REC/f"results/R266-p{index}"
    failed = roster(parent,index,sha)
    clock = {}
    dest.mkdir()
    sources = {f:digest(HERE/f) for f in ("partial_challenge.py","partial_child.py","sim_cli.py",
                          "copy_challenge.py","copy_method.py","copy_replay.py")}
    write(dest/"inputs.json",dict(job=os.environ["SLURM_JOB_ID"],index=index,sha=sha,cpus=cores,
                                  parent=digest(parent/"verified.json"),sources=sources))
    attempts,scores = [],[]
    for record in candidates:
        name = record["parent"]
        if name not in failed:
            continue
        case = dict(condition=record["condition"],seed=record["seed"])
        base = REC/f"results/R253-p{index}"/name
        fields = failed.pop(name)
        rule = fields["details"][-1]
        if (rule["policy"]!="mask" or fields["case"]!=name or digest(base/"status.json")!=fields["status"]
                or read(base/"status.json")["status"]=="complete"):
            raise ValueError("Not a failed original")
        if not rule["admissible"]:
            attempts.append(dict(**case,case=name,status="insufficient_redundancy"))
            continue
        root = dest/name
        path = dest/(name+".markers.json")
        write(path,fields["markers"])
        prepared = sim_cli.case_inputs(record,ROOT.name)
        fallback = sim_cli.sim.failure
        with timed(clock,"phy_"+name),patch.object(sim_cli,"command_for",adapt(sim_cli.command_for,path)),\
                patch.object(sim_cli.sim,"failure",lambda code,log:classify_failure(code,log,fallback)):
            value = sim_cli.run_arm(root,"phy",prepared,build)
        status = dict(**case,**value)
        attempts.append(status)
        write(root/"status.json",status)
        print(name,value["status"],flush=True)
        if value["status"]!="complete":
            continue
        check_run(root,base,fields)
        with timed(clock,"project_"+name):
            predictions = predict(root,TAXA)
        with timed(clock,"score_"+name):
            detail = [dict(**case,**r) for r in evaluate(predictions,prepared,value)]
            table(root/"contrast.tsv",detail)
            scores.extend(detail)
    if failed:
        raise ValueError("Unaccounted marker failure")
    if attempts:
        table(dest/"attempts.tsv",attempts)
    if scores:
        table(dest/"scores.tsv",scores)
    validate()
    verified(sha)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],clock=clock,dataset=f"p{index}",
            files={f.name:digest(f) for f in dest.iterdir() if f.is_file()}))


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("index",type=int,choices=range(SHARDS))
    p.add_argument("sha")
    args = p.parse_args()
    run(REC/f"results/R267-p{args.index}",args.index,args.sha)
