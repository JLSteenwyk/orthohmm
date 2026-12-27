"""R896. Run predeclared interventions without reading truth labels."""
import os
import shutil
import sys
from unittest.mock import patch

import representation_runs as runs
from common import HERE, digest, read, task_cpus, write
from report import table


WORKER = HERE/"tie_worker.py"
PLAN = HERE/"TIE_EXPOSURE.md"
COMMAND = runs.src.command
KINDS = ("matched","genes")
CELLS = (("seq","recovery",("sham","R")),("phy","control",("sham","T")),
         ("phy","recovery",("sham","R","T","RT")))


def signature():
    return runs.sim.canonical([runs.signature(),*(digest(p) for p in (WORKER,PLAN,__file__))])


def plan(mapping,kind,mode,arm,code):
    if (kind not in KINDS or (mode,arm,code) not in
            {(m,a,t) for m,a,options in CELLS for t in options}):
        raise ValueError("Undeclared cell")
    if set(mapping)&set(mapping.values()) or len(mapping)!=len(set(mapping.values())):
        raise ValueError("Not a reversible contrast")
    rename = mapping if kind=="matched" else {v:k for k,v in mapping.items()}
    return dict(worker=digest(WORKER),kind=kind,mode=mode,arm=arm,switch=code,rename=rename)


def program(source,child,n,mode,arm):
    args = COMMAND(source,child,n,mode,arm)
    if args[:3]!=["python","-m","orthohmm"] or n!=4:
        raise ValueError("Unexpected invocation")
    return ["python","-B",str(WORKER),*args[3:]]


def run(name,expected,limit=None):
    from fresh_cli import timing
    if task_cpus()!=4 or expected!=signature():
        raise ValueError("Changed protocol or worker")
    dest = runs.BASE/name
    dest.mkdir()
    cores = list(timing.pin_cores(4))
    setup = runs.stock.environment(dest)
    part = int(name.split("-p")[1])
    selected = [r for r in runs.panel(part) if r["kind"] in KINDS]
    if limit:
        selected = [r for r in selected if runs.rep.identity(r)==limit]
        if len(selected)!=2:
            raise ValueError("Unknown pilot")
    out = []
    for row in selected:
        path,_,_ = runs.rep.audit(row,runs.BASE,runs.INPUTS)
        original = runs.rep.load(runs.rep.source(row,runs.BASE))
        mapping = runs.rep.mapping(original,"genes")["genes"]
        for mode,arm,options in CELLS:
            for code in options:
                if shutil.disk_usage(dest).free<220*1024**3:
                    raise OSError("Reserved storage")
                child = runs.path(dest/code,row,mode,arm)
                child.mkdir(parents=True)
                write(child/"ties.json",plan(mapping,row["kind"],mode,arm,code))
                with patch.object(runs.src,"command",program):
                    entry = runs.run_one(dest/code,row,path,mode,arm,setup,cores)
                if entry["status"]!="complete" or not (child/"contrast.json").is_file():
                    raise ValueError(f"Incomplete intervention: {child}")
                out.append(dict(switch=code,plan=digest(child/"ties.json"),
                                contrast=digest(child/"contrast.json"),**entry))
        if runs.rep.footprint(path)!=row["observed"]:
            raise ValueError("Input changed")
        table(dest/"attempts.tsv",out)
    if signature()!=expected or len(out)!=8*len(selected):
        raise ValueError("Different coverage")
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=f"p{part}",
          driver=expected,pilot=limit,installation=digest(runs.stock.APP/"verified.json"),
          source=digest(runs.INPUTS/"verified.json"),files={"attempts.tsv":digest(dest/"attempts.tsv")}))


if __name__=="__main__":
    run(*sys.argv[1:])
