"""R291. Strict first; allow ranked masked markers on abstention only."""
import os
from pathlib import Path
import sys
from unittest.mock import patch

# Load the local module before legacy timing imports reorder sys.path.
from marker_topology import truth_path
import partial_markers as selection
from partial_challenge import adapt,check_run
from marker_panel import design,verify
from partial_review import topology
from common import REC,PHY,digest,read,timed,task_cpus,write
from fragment_runs import audit
from stress_cli import validate,classify_failure
from report import table
import sim_cli

SHARDS = 4
if Path(sys.modules[truth_path.__module__].__file__).resolve().parent!=Path(__file__).resolve().parent:
    raise ImportError("Expected recall campaign marker_topology")


def cases(size,index,sha):
    _,seeds = design(size)
    if index not in range(SHARDS):
        raise ValueError("Invalid index")
    return [r for r in verify(size,sha) if r["seed"] in seeds[index::SHARDS]]


def use_mask(status,details=None):
    if status=="complete":
        if details is not None:
            raise ValueError("Strict success cannot be replaced")
        return False
    if status not in ("no_connected_markers","no_eligible_markers"):
        raise ValueError("Unexpected failure")
    if details is None or details["policy"]!="mask" or details["admissible"]!=(details["minimum_cut"]>=3):
        raise ValueError("Invalid selection")
    return details["admissible"]


def masks(folder,size):
    with patch.object(selection,"TAXA",size):
        _,fields = selection.analyze(folder)
    return fields


def launch(folder,mode,prepared,build,clock,arm,markers=None):
    fallback = sim_cli.sim.failure
    original = sim_cli.command_for
    name = prepared[0]
    call = adapt(original,markers) if markers is not None else original
    with timed(clock,arm+"_"+name),patch.object(sim_cli,"command_for",call),\
            patch.object(sim_cli.sim,"failure",lambda c,s:classify_failure(c,s,fallback)):
        value = sim_cli.run_arm(folder,mode,prepared,build)
    write(folder/"status.json",value)
    return value


def outcome(dest,item,size,prepared):
    name = item["parent"]
    a,b,c = [dest/f/name for f in ("sequence","strict","rescue")]
    seq,strict = [read(path/"status.json") for path in (a,b)]
    if seq["status"]!="complete" or strict["case"]!=name or prepared[0]!=name:
        raise ValueError("Invalid base")
    rows = [("sequence",a,seq),("strict",b,strict)]
    status = strict["status"]
    proof = {}
    arm = "strict"
    rule = {}
    if status!="complete":
        options = masks(b,size)
        if read(b/"choices.json")!=options:
            raise ValueError("Changed policy")
        proof["choices"] = digest(b/"choices.json")
        rule = options["details"][-1]
    if use_mask(status,rule or None):
        if read(b/"markers.json")!=options["markers"]:
            raise ValueError("Different marker set")
        proof["markers"] = digest(b/"markers.json")
        result = read(c/"status.json")
        rows.append(("rescue",c,result))
        arm = "rescue"
        if result["status"]=="complete":
            check_run(c,b,options)
        else:
            arm = "rescue_failed"
    elif c.exists():
        raise ValueError("Unregistered intervention")
    elif status!="complete":
        arm = "abstain"
    shared = None
    scores = []
    info = dict(taxa=size,condition=item["condition"],seed=item["seed"],case=name)
    for role,folder,result in rows:
        mode = "seq" if role=="sequence" else "phy"
        meta,pairs = audit(folder,mode,result,prepared)
        if shared is not None and meta["hits"]!=shared:
            raise ValueError("Different search evidence")
        shared = meta["hits"]
        cmd = read(folder/"command.json")
        if (cmd["build"]!=str(REC/"frozen01") or "--species_tree" in cmd["cmd"]
                or "--family_recovery" not in cmd["cmd"]
                or (role=="rescue")!=any(Path(x).name=="partial_child.py" for x in cmd["cmd"])):
            raise ValueError("Wrong build or invocation")
        proof[role] = dict(status=digest(folder/"status.json"),**{k:v for k,v in meta.items() if k!="status"})
        scores.append(dict(taxa=size,condition=item["condition"],seed=item["seed"],role=role,**result))
        if role=="sequence":
            control = pairs
    metrics = {}
    if arm in ("strict","rescue"):
        src = truth_path(dict(stage=design(size)[0].name,condition=item["condition"],seed=str(item["seed"])))
        last = rows[-1]
        metrics = topology(src,last[1]/"out"/PHY/"species_tree.rooted.nwk")
        if metrics.pop("taxa")!=size:
            raise ValueError("Wrong taxon count")
        metrics.update({"d_"+k:last[2][k]-seq[k] for k in ("precision","recall","f1")})
        truth = {tuple(sorted(p)) for p in prepared[1]["ortholog_pairs"]}
        metrics.update(new_tp=len((pairs-control)&truth),lost_tp=len((control-pairs)&truth),
                       new_fp=len((pairs-control)-truth),removed_fp=len((control-pairs)-truth))
    result = dict(**info,strict=status,conclusion=arm,eligible=arm in ("rescue","rescue_failed"),
                  minimum_cut=rule.get("minimum_cut"),selected=rule.get("markers"),
                  masked=rule.get("masked"),**metrics)
    return result,scores,proof


def run(dest,size,index,sha):
    if task_cpus()!=4:
        raise ValueError("Require 4 cores")
    cpus = sim_cli.sim.pin_cores(4)
    build = validate()
    inputs = cases(size,index,sha)
    dest.mkdir()
    for name in ("sequence","strict","rescue"):
        (dest/name).mkdir()
    write(dest/"inputs.json",dict(size=size,index=index,identity=sha,source=digest(__file__),
          cpus=cpus,job=os.environ["SLURM_JOB_ID"],audit=digest(sys.modules[audit.__module__].__file__)))
    attempts,scores,receipts,clock = [],[],{},{}
    for item in inputs:
        prepared = sim_cli.case_inputs(item,design(size)[0].name)
        name = prepared[0]
        a,b,c = [dest/f/name for f in ("sequence","strict","rescue")]
        launch(a,"seq",prepared,build,clock,"sequence")
        strict = launch(b,"phy",prepared,build,clock,"strict")
        if strict["status"]!="complete":
            with timed(clock,"select_"+name):
                options = masks(b,size)
                write(b/"choices.json",options)
            if use_mask(strict["status"],options["details"][-1]):
                marker_path = b/"markers.json"
                write(marker_path,options["markers"])
                launch(c,"phy",prepared,build,clock,"rescue",marker_path)
        with timed(clock,"audit_"+name):
            output,detail,receipts[name] = outcome(dest,item,size,prepared)
            attempts.append(output)
            scores.extend(detail)
            print(name,output["conclusion"],flush=True)
    if validate()!=build or cases(size,index,sha)!=inputs:
        raise ValueError("Changed panel")
    table(dest/"attempts.tsv",attempts)
    table(dest/"scores.tsv",scores)
    write(dest/"checks.json",receipts)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],clock=clock,dataset=f"x{size}p{index}",
          files={f.name:digest(f) for f in dest.iterdir() if f.is_file()}))


if __name__=="__main__":
    size,index = map(int,sys.argv[1:3])
    run(REC/f"results/R291-x{size}p{index}",size,index,sys.argv[3])
