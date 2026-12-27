"""R704/705. Execute one locked history in four nested contexts, in fresh directories."""
import os
from pathlib import Path
from shutil import disk_usage
import sys

import broad_panel as design
from broad_panel import cli,peer,source
from common import REC,digest,task_cpus,timed,write
from report import table


def inputs(i,stamp):
    plans,tool = design.manifest(i,stamp)
    gen = REC/f"results/R703-p{i}"
    meta = source(gen)
    cases = meta["cases"]
    seed = design.SEEDS[i]
    if (meta["protocol"]!=stamp or meta["script"]!=digest(design.__file__) or
            meta["selection"]!=design.check(cases,design.ROOT/str(seed),seed)[0]):
        raise ValueError("Changed history")
    return {r["taxa"]:r for r in cases},plans,tool,digest(gen/"verified.json")


def schedule(plans,i,j,n,other):
    trial = [r for r in plans if int(r["context"])==j and (r["arm"]=="of")==other]
    order = [(r["mode"],r["arm"]) for r in trial]
    if (n!=design.order(i)[j] or any(int(r["seed"])!=design.SEEDS[i] or
         int(r["taxa"])!=n or int(r["position"])!=k for k,r in enumerate(trial)) or
         (other and sorted(order)!=[("phy","of"),("seq","of")]) or
         (not other and order!=cli.sequence(i,j))):
        raise ValueError("Unplanned trial")
    return order


def record(item,mode,batch):
    _,_,files,owners,species = peer.sim.case_inputs(item,"broad")
    inventory = {Path(f["absolute_path"]).name:f["sha256"] for f in files}
    return dict(phase="broad",condition=item["condition"],seed=item["seed"],proteomes=len(species),
            genes=len(owners),positive_pairs=item["pairs"],truth=item["truth_sha256"],
            input_digest=peer.compact_hash(sorted(inventory.items())),mode=mode,batch=batch)


def run(name,i,stamp):
    run_id,dataset = name.split("-")
    if task_cpus()!=4 or run_id not in ("R704","R705") or dataset!=f"p{i}":
        raise ValueError("Require four physical cores and one planned index")
    other = run_id=="R705"
    cores = cli.cli.sim.pin_cores(4)
    build = cli.cli.builds()
    cases,plans,tool,parent = inputs(i,stamp)
    dest = REC/"results"/name
    dest.mkdir()
    output,proofs,clock = [],{},{}
    for j,n in enumerate(design.order(i)):
        if disk_usage(dest).free < 200*1024**3:
            raise ValueError("Reserve reached")
        item = cases[n]
        order = schedule(plans,i,j,n,other)
        if other:
            for mode,_ in order:
                case = item["parent"]+"-"+mode
                with timed(clock,case):
                    result = peer.one(record(item,mode,name),item,dest/case,tool)
                output.append(dict(taxa=n,seed=item["seed"],arm="of",**result))
        else:
            data,proof = cli.exercise(dest,item,build,order,clock)
            output.extend(data)
            proofs[item["parent"]] = proof
    if (len(output)!=(8 if other else 16) or build!=cli.cli.builds() or
            (cases,plans,tool,parent)!=inputs(i,stamp)):
        raise ValueError("Trials differ from design")
    table(dest/"attempts.tsv",output)
    files = {str(f.relative_to(dest)):digest(f) for f in dest.rglob("*") if f.is_file()
             and (f.parent==dest or f.name in ("status.json","audit.json","command.json","verified.json"))}
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],clock=clock,dataset=dataset,
             protocol=stamp,script=digest(__file__),source=parent,cores=cores,proofs=proofs,files=files))


if __name__=="__main__":
    run(sys.argv[1],int(sys.argv[2]),sys.argv[3])
