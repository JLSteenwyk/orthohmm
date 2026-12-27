"""R601/602. Taxon-perturbed recovery from independent relay hits on fixed source groups."""
import os
import sys

import numpy as np

import relay_groups as rg
import screen_prior as previous
from common import REC, HERE, digest, read, timed, write
from panel import rows
from report import table

ti,pi = previous.ti,previous.pi


def require_new(g,signals,owner):
    a,b = g[signals["x"]],g[signals["y"]]
    same = (owner[a]==owner[b]) & signals["novel"]
    keep = np.zeros(len(owner),bool)
    keep[owner[a[same]]] = True
    projected = np.where(keep[owner],owner,np.arange(len(owner),dtype=owner.dtype))
    if not np.array_equal(projected[projected],projected):
        raise ValueError("Partial removal")
    return projected


def versions(d,mode,g,kind):
    name = mode+"_"+kind
    signals = ti.cache(d,"R600",name+"_votes")
    if not np.array_equal(signals["groups"],g):
        raise ValueError("Changed groups")
    projections = ti.cache(d,"R600",name)
    for base,guard,owner in rg.prior.si.variants(g,signals,projections):
        for layer in ("all","new"):
            p = owner if layer=="all" else require_new(g,signals,owner)
            yield kind+"."+base+"."+guard+"."+layer,p


def matched(mode):
    source = "R577" if mode=="seq" else "R578"
    info = {(r["experiment"],r["endpoint"]):r for r in rows(HERE/(source+"_scores.tsv"))}
    return info,source


def contrast(item,model,prior):
    _,base,control,guard,layer = model.split(".")
    ref = prior[".".join(("targeted",base,control,guard)),item["endpoint"]]
    return {"vs_no_relay_"+k:(item[k]-float(ref[k]) if layer=="all" else item["vs_selected_delta_"+k])
            for k in ("precision","recall","f1")}


def run(ds,dest,mode):
    ti.validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"input"):
        folder,ticket = rg.rc.prior("R600",ds)
        info = read(folder/"verified.json")
        if (info["code"]!=digest(rg.__file__) or info["method"]!=digest(rg.prior.__file__)
           or info["chosen"]!=digest(REC/f"results/R570b-{ds}/verified.json")):
            raise ValueError("Wrong R600 input")
        d = ti.Dataset(ds)
        baseline = ti.controls(d)[-1]
        g,selected,_,stamp = previous.load(d,mode)
        current = pi.evaluation(d,mode,g,selected)
        control,source = matched(mode)
    with timed(clock,"screen"):
        out = []
        for kind in rg.CHANNELS:
            for model,owner in versions(d,mode,g,kind):
                for item in pi.metrics(d,mode,g,owner,selected,current,baseline):
                    out.append(dict(experiment=model,**item,**contrast(item,model,control)))
        if len(out)!=48*len(d.refs) or len({r["experiment"] for r in out})!=48:
            raise ValueError("Incomplete panel")
        table(dest/"scores.tsv",out)
    ti.validate()
    write(dest/"verified.json",dict(dataset=ds,clock=clock,job=os.environ["SLURM_JOB_ID"],
          code=digest(__file__),parent=ticket,chosen=stamp,mode=mode,
          ablation=digest(HERE/(source+"_scores.tsv")),files={"scores.tsv":digest(dest/"scores.tsv")}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2],sys.argv[3])
