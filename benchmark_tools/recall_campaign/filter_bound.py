"""R673..676. Primary search intervention, never a settings screen."""
import os
import sys
from unittest.mock import patch

import numpy as np

import order_experiment as baseline
from common import HERE,REC,WORKING,digest,read,task_cpus,write
from fragment_runs import hits
from panel import rows
from partial_review import source
from report import table

cli = baseline.path_cli
audit = baseline.cli.audit
MODES = ("seq","phy")
ARMS = {"R674b":"base","R675b":"one","R676":"all"}
MANIFEST = REC/"simulation"/"validation"/"verified.json"
STAMP = "86c3da7e3a93b06e4706bf46083dd15f02f14f44412fb60e592a4174c34e41ea"
CODES = ("filter_bound.py","filter_trial.py","sim_cli.py","order_experiment.py",
         "fragment_runs.py","founder_controls.py","stress_cli.py")
WRAPPER = HERE/"filter_trial.py"
ROOT = REC/"results"/"R673b-all"


def code():
    return {k:digest(HERE/k) for k in CODES}


def cases():
    if digest(MANIFEST)!=STAMP:
        raise ValueError("Unverified cohort")
    inputs = read(MANIFEST)
    data = inputs["datasets"]
    if (inputs["stage"]!="validation" or len(data)!=35 or
            {r["seed"] for r in data}!=set(range(73261101,73261106)) or
            len({r["condition"] for r in data})!=7 or len({(r["condition"],r["seed"]) for r in data})!=35):
        raise ValueError("Require exposed cases only")
    return data


def checkpoint(folder,owners):
    path = folder/"out"/WORKING/"high_sensitivity_checkpoint"
    genes = (path/"gene_names.txt").read_text().splitlines()
    if set(genes)!=set(owners) or len(genes)!=len(owners):
        raise ValueError("Wrong universe")
    i,j,w = (np.load(path/("hit_"+k+".npy"),allow_pickle=False) for k in ("queries","targets","scores"))
    if (not i.shape==j.shape==w.shape or np.any(~np.isfinite(w)) or
            any(np.any((v<0)|(v>=len(genes))) for v in (i,j))):
        raise ValueError("Invalid observation")
    result = {(genes[a],genes[b]):float(x) for a,b,x in zip(i,j,w)}
    if len(result)!=len(i):
        raise ValueError("Repeated hits")
    return result


def lock():
    baseline.cli.builds()
    roster = cases()
    original = {r["run"]:r["sha256"] for r in rows(HERE/"R102_jobs.tsv")}
    records = []
    for i,row in enumerate(roster):
        name,truth,records_in,owners,species = cli.case_inputs(row,"validation")
        batch = f"R102p{i//7*7}-validation"
        folder = REC/"results"/batch
        source(folder,original[batch])
        ref = folder/name/"seq"
        meta = hits(ref)
        if meta!=hits(folder/name/"phy"):
            raise ValueError("Different reference searches")
        observations = checkpoint(ref,owners)
        if row["seed"]!=73261101+i//7:
            raise ValueError("Inconsistent shard")
        records.append(dict(index=i,case=name,condition=row["condition"],seed=row["seed"],
             truth=row["truth_sha256"],n=len(owners),taxa=len(records_in),references=len(truth["ortholog_pairs"]),
             batch=batch,base_hits=len(observations),exhaustive=len(owners)**2,**meta))
    ROOT.mkdir()
    table(ROOT/"plan.tsv",records)
    write(ROOT/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset="all",script=digest(__file__),
        code=code(),manifest=STAMP,files={"plan.tsv":digest(ROOT/"plan.tsv")}))


def require(folder,case,record,prepared,arm,mode):
    evidence,keys = audit(folder,mode,record,prepared)
    if arm=="base" and evidence["hits"]!={k:case[k] for k in evidence["hits"]}:
        raise ValueError("Control not identical")
    old = REC/"results"/case["batch"]/case["case"]/"seq"
    if hits(old)!={k:case[k] for k in evidence["hits"]}:
        raise ValueError("Lost historical reference")
    obs = checkpoint(folder,prepared[3])
    ref = checkpoint(old,prepared[3])
    if not ref.items()<=obs.items() or len(ref)!=int(case["base_hits"]):
        raise ValueError("Discarded primary evidence")
    control = baseline.verify_calls(folder,int(case["taxa"]))
    if ((arm=="all" and control["candidates"]!=int(case["exhaustive"]))
            or (arm=="base" and control["rerouted"]) or len(obs)>control["candidates"]):
        raise ValueError("Incomplete primary intervention")
    command = read(folder/"command.json")
    if (command["cmd"][1:3]!=[str(WRAPPER),arm] or "--family_recovery" not in command["cmd"]
            or command["build"]!=str(REC/"frozen01")):
        raise ValueError("Unexpected trial")
    control.update(hits=len(obs),new_hits=len(obs)-len(ref),status_sha=digest(folder/"status.json"))
    return evidence,keys,control,obs


def load(stamp):
    plan = source(ROOT,stamp)
    if plan["code"]!=code() or plan["manifest"]!=STAMP:
        raise ValueError("Changed design")
    return list(zip(cases(),rows(ROOT/"plan.tsv"),strict=True))


def run(label,stamp):
    series,shard = label.split("-")
    arm = ARMS[series]
    idx = int(shard.removeprefix("p"))
    if idx not in range(5) or task_cpus()!=4:
        raise ValueError("Invalid resource plan")
    cores = cli.sim.pin_cores(4)
    build = baseline.cli.builds()["phy"]
    data = load(stamp)
    path = REC/"results"/label
    path.mkdir()
    totals,proofs = [],{}
    native,original = cli.command_for,cli.sim.failure

    def command(*args,**kw):
        cmd = baseline.instrument(native,WRAPPER,*args,**kw)
        return [*cmd[:2],arm,*cmd[2:]]

    for j,(item,case) in enumerate(data[7*idx:7*idx+7]):
        prepared = cli.case_inputs(item,"validation")
        name = case["case"]
        if prepared[0]!=name or int(case["index"])!=j+7*idx:
            raise ValueError("Wrong case")
        root = path/name
        root.mkdir()
        proofs[name] = {}
        for mode in MODES if (idx+j)%2==0 else MODES[::-1]:
            dest = root/mode
            with patch.object(cli,"command_for",command),patch.object(cli.sim,"failure",
                    lambda c,log:baseline.cli.classify_failure(c,log,original)):
                record = cli.run_arm(dest,mode,prepared,build)
            write(dest/"status.json",record)
            proof,_,extra,obs = require(dest,case,record,prepared,arm,mode)
            proofs[name][mode] = proof
            if record["status"]=="complete":
                metrics = read(dest/"metrics.json")
                if metrics["counts"]["search_candidates"]!=extra["candidates"]:
                    raise ValueError("Different CLI and probe totals")
                search = metrics["stages"]["search"]
                extra.update(search_s=search["wall_s"],search_cpu_s=search["user_cpu_s"]+search["system_cpu_s"],
                             rss_gib=metrics["peak_process_tree_rss_gib"])
            row = dict(condition=case["condition"],seed=item["seed"],arm=arm,**record,**extra)
            totals.append(row)
            print(name,arm,mode,extra,record["status"],flush=True)
        if proofs[name]["seq"]["hits"]!=proofs[name]["phy"]["hits"]:
            raise ValueError("Changed initial searches")
    if code()!=source(ROOT,stamp)["code"] or build!=baseline.cli.builds()["phy"]:
        raise ValueError("Changed runtime")
    table(path/"attempts.tsv",totals)
    files = {str(p.relative_to(path)):digest(p) for p in path.rglob("*")
             if p.is_file() and (p.name in ("attempts.tsv","status.json","audit.json","command.json"))}
    write(path/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=shard,script=digest(__file__),
        cohort=stamp,arm=arm,cores=cores,proofs=proofs,files=files))


if __name__=="__main__":
    if sys.argv[1]=="R673b-all":
        lock()
    else:
        run(*sys.argv[1:])
