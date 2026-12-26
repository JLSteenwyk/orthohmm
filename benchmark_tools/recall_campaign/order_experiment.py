"""Screen a research-only primary search wrapper on paired order stress histories."""
from pathlib import Path
import os
import sys
from unittest.mock import patch

import order_review as baseline
from common import HERE,REC,digest,read,task_cpus,timed,write
from panel import rows
from partial_review import source
from report import table

trial=baseline.trial
cli=trial.cli
path_cli=cli.cli


def instrument(command,wrapper,method,*args,**kwargs):
    cmd=command(method,*args,**kwargs)
    if cmd[1:3]!=["-m","orthohmm"]:
        raise ValueError("Unexpected entry point")
    return [cmd[0],str(wrapper),*cmd[3:]]


def verify_calls(path,n):
    calls=set()
    candidates=rerouted=0
    with (path/"native.log").open() as stream:
        for line in stream:
            if "PROBE_PAIR " not in line:
                continue
            a,b,total,changed=line.split("PROBE_PAIR ")[-1].split()
            if (a,b) in calls or not 0<=int(changed)<=int(total):
                raise ValueError("Invalid scorer counters")
            calls.add((a,b))
            candidates+=int(total)
            rerouted+=int(changed)
    names={p.name for p in (path/"input").iterdir()}
    if len(names)!=n or calls!={(a,b) for a in names for b in names}:
        raise ValueError("Missing or repeated species pairs")
    return dict(candidates=candidates,rerouted=rerouted)


def run_case(base,wrapper,item,mode,build):
    prepared=path_cli.case_inputs(item,"order")
    folder=base/mode
    original=path_cli.command_for
    fallback=path_cli.sim.failure
    with patch.object(path_cli,"command_for",lambda *a,**k:instrument(original,wrapper,*a,**k)),\
         patch.object(path_cli.sim,"failure",lambda code,log:cli.classify_failure(code,log,fallback)):
        result=path_cli.run_arm(folder,mode,prepared,build)
    write(folder/"status.json",result)
    proof,keys=cli.audit(folder,mode,result,prepared)
    if keys is not None and keys!=baseline.pairs(folder,mode,prepared[3]):
        raise ValueError("Scoring identity mismatch")
    meta=verify_calls(folder,item["taxa"])
    meta.update(digest=digest(folder/"status.json"),**result)
    if keys is not None:
        m=read(folder/"metrics.json")
        meta["search_s"]=m["stages"]["search"]["wall_s"]
        meta["search_cpu_s"]=sum(m["stages"]["search"][q+"_cpu_s"] for q in ("user","system"))
    cmd=read(folder/"command.json")
    if cmd["cmd"][1]!=str(wrapper) or "--family_recovery" not in cmd["cmd"] or cmd["build"]!=str(build):
        raise ValueError("Different trial")
    return proof,meta,keys,set(map(tuple,prepared[1]["ortholog_pairs"])),prepared[3]


def conduct(dest,ds,i,cases,script,files,old,previous,source_stamp,stamp):
    if task_cpus()!=4:
        raise ValueError("Require four physical CPU cores")
    cores=path_cli.sim.pin_cores(4)
    build=cli.builds()
    wrapper=HERE/script
    codes={k:digest(HERE/k) for k in [script,*files]}
    dest.mkdir()
    clock,output,proofs,comparisons={},[],{},[]
    for j,item in enumerate(cases):
        key=item["parent"]
        base=dest/key
        base.mkdir()
        proofs[key]={}
        tag=dict(taxa=item["taxa"],seed=item["seed"],context=item["context"])
        checkpoint=None
        for mode in (("seq","phy") if (i+j)%2==0 else ("phy","seq")):
            with timed(clock,key+"_"+mode):
                proof,row,proposals,goal,owners=run_case(base,wrapper,item,mode,build["phy"])
            proofs[key][mode]=proof
            if checkpoint is not None and proof["hits"]!=checkpoint:
                raise ValueError("Different hits")
            checkpoint=proof["hits"]
            output.append(dict(**tag,**row))
            if proposals is None:
                continue
            root=old/key/("recovery_"+mode)
            anchor=previous["proofs"][key]["recovery_"+mode]
            if digest(root/"audit.json")!=anchor["audit"]:
                raise ValueError("Prior audit differs")
            prior=baseline.pairs(root,mode,owners)
            start=baseline.counts(prior,goal,owners)
            if any(float(read(root/"status.json")[k])!=start[k] for k in ("precision","recall","f1","tp","fp","fn")):
                raise ValueError("Prior calls differ")
            changes=baseline.delta(prior,proposals,goal)
            marginal=changes["added_tp"]+changes["added_fp"]
            controls={"original_"+k:v for k,v in start.items()}
            contrasts={"d_"+k:row[k]-start[k] for k in baseline.MEASURES}
            comparisons.append(dict(**tag,mode=mode,**controls,**contrasts,**changes,
                    marginal=changes["added_tp"]/marginal if marginal else None))
    if build!=cli.builds() or any(digest(HERE/k)!=v for k,v in codes.items()):
        raise ValueError("Build changed")
    table(dest/"attempts.tsv",output)
    table(dest/"contrasts.tsv",comparisons)
    docs={str(f.relative_to(dest)):digest(f) for f in dest.rglob("*") if f.is_file()
             and (f.parent==dest or f.name in ("status.json","audit.json","command.json"))}
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],clock=clock,dataset=ds,
          code=digest(__file__),experiment=codes,source=source_stamp,original=stamp,cores=cores,
          proofs=proofs,files=docs))


def run(dest,i,script,files):
    ds=f"x24p{i}"
    allcases,stamp=trial.inputs(24,i)
    row,=(v for v in rows(HERE/"R486_jobs.tsv") if v["dataset"]==ds)
    root=REC/("results/R486-"+ds)
    previous=source(root,row["sha256"])
    cases=[v for v in allcases if v["taxa"]==24]
    if previous["source"]!=stamp or len(cases)!=2 or any(Path(k).name!=k for k in [script,*files]):
        raise ValueError("Mismatched comparison")
    conduct(dest,ds,i,cases,script,files,root,previous,stamp,row["sha256"])


if __name__=="__main__":
    run(REC/"results"/sys.argv[1],int(sys.argv[2]),sys.argv[3],sys.argv[4:])
