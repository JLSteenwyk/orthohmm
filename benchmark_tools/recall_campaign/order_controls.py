"""R486. Production comparisons with fixed histories and matched tip sets."""
import os
import random
import sys
from unittest.mock import patch

import founder_controls as cli
import order_panel as design
from common import REC,HERE,digest,read,timed,write,task_cpus
from panel import rows
from partial_review import source
from report import table

MODES = ("seq","phy")
ARMS = ("control","recovery")


def inputs(size,i):
    name = f"x{size}p{i}"
    folder = REC/("results/R485-"+name)
    row, = (r for r in rows(HERE/"R485_jobs.tsv") if r["dataset"]==name)
    data = source(folder,row["sha256"])
    seed = design.SEEDS[i]
    place = design.ROOT/str(seed)
    tree = design.model.tree(size,random.Random(seed))
    history = read(place/"histories.json")
    moved,events = design.mark(tree,history,seed)
    cases = data["cases"]
    if (data["dataset"]!=name or data["code"]!=digest(design.__file__) or data["engine"]!=digest(design.model.__file__)
        or data["scale"]!=.75 or data["model"]!="WAG" or data["subset"]!=design.lineages(tree,seed)
        or any(r["seed"]!=seed or r["tree"]!=digest(place/"species.nwk") or
           r["history"]!=digest(place/"histories.json") or r["parent"]!=f"{r['condition']}_{seed}" for r in cases)
        or len({r["parent"] for r in cases})!=4 or sum(v["moved"] for v in events)!=len(moved)):
        raise ValueError("Inconsistent generator")
    design.check(cases,history,moved,data["subset"])
    return cases,row["sha256"]


def sequence(i,j):
    modes = MODES[::-1] if (i//2+j)%2 else MODES
    arms = ARMS[::-1] if (i+j)%2 else ARMS
    return [(m,a) for m in modes for a in arms]


def exercise(base,item,build,order,clock):
    preparation = cli.cli.case_inputs(item,"order")
    name = item["parent"]
    if name!=preparation[0]:
        raise ValueError("Changed condition label")
    path = base/name
    path.mkdir()
    data,proofs,hit_data = [],{},None
    for mode,arm in order:
        label = arm+"_"+mode
        saved = path/label
        frozen = build["phy" if arm=="recovery" else "control"]
        fallback = cli.cli.sim.failure
        with timed(clock,name+"_"+label),patch.object(cli.cli.sim,"failure",
                lambda code,log:cli.classify_failure(code,log,fallback)):
            result = cli.cli.run_arm(saved,mode,preparation,frozen)
        write(saved/"status.json",result)
        proof,_ = cli.audit(saved,mode,result,preparation)
        cmd = read(saved/"command.json")
        if (("--family_recovery" in cmd["cmd"])!=(arm=="recovery")
            or cmd["build"]!=str(frozen) or hit_data is not None and hit_data!=proof["hits"]):
            raise ValueError("Non-equivalent control or search")
        hit_data = proof["hits"]
        proofs[label]=proof
        data.append(dict(taxa=item["taxa"],context=item["context"],arm=arm,seed=item["seed"],**result,
                         sha=digest(saved/"status.json"),command=proof["command"],log=proof["log"]))
    for m in MODES:
        cli.validate_pair(*(proofs[v+"_"+m] for v in ARMS))
    return data,proofs


def run(dest,size,i):
    if task_cpus()!=4:
        raise ValueError("Require 4 physical cores")
    cores = cli.cli.sim.pin_cores(4)
    build = cli.builds()
    cases,stamp = inputs(size,i)
    dest.mkdir()
    output,proofs,clock = [],{},{}
    for j,r in enumerate(cases):
        data,meta = exercise(dest,r,build,sequence(i,j),clock)
        output.extend(data)
        proofs[r["parent"]] = meta
    if len(output)!=16 or build!=cli.builds() or (cases,stamp)!=inputs(size,i):
        raise ValueError("Unexpected trial set")
    table(dest/"attempts.tsv",output)
    files = {str(f.relative_to(dest)):digest(f) for f in dest.rglob("*") if f.is_file()
             and (f.parent==dest or f.name in ("status.json","audit.json","command.json"))}
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],clock=clock,dataset=f"x{size}p{i}",
            driver=digest(__file__),code=digest(cli.cli.__file__),auditor=digest(cli.audit.__code__.co_filename),
            source=stamp,cores=cores,proofs=proofs,files=files))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1],int(sys.argv[2]),int(sys.argv[3]))
