"""R556. Verify forest census, then measure potential only, never score a family closure."""
import os
import sys

import numpy as np

import giant_forest as gf
from common import HERE, REC, digest, read, timed, write
from panel import rows
from reference import Dataset
from report import table
from scores import Outcome
from screen_combine import cache


def source(d):
    folder = REC/f"results/R555-{d.name}"
    note = read(folder/"verified.json")
    ctx,old,receipt,lengths = gf.inputs(d)
    graph = REC/f"results/R523-{d.name}/network.npz"
    if (note["code"]!=digest(gf.__file__) or note["dataset"]!=d.name or note["source"]!=receipt
            or note["network"] != digest(graph)
            or any(digest(folder/f)!=v for f,v in note["files"].items())):
        raise ValueError("Stale forest")
    census = list(rows(folder/"census.tsv"))
    expected = {m+str(cap) for cap in gf.CAPS for m in gf.METHODS}
    if len(census)!=len(expected) or {r["arm"] for r in census}!=expected:
        raise ValueError("Missing treatment")
    return (ctx,old,lengths),census,digest(folder/"verified.json")


def segment(d,data,row):
    ctx,old,lengths = data
    active = ctx["regime"][ctx["block"]]==3
    block = cache(d,"R555",row["arm"])["block"]
    result = gf.describe(d,block,old["groups"],active,lengths,int(row["cap"]))
    use = (result["regime"]>0)[block]
    check = dict(original=active.sum(),contexts=(result["regime"]>0).sum(),
                 pilot=result["pilot"].sum(),genes=use.sum(),eligible=(use & result["intact"]).sum(),
                 work=result["work"][result["regime"]>0].sum())
    if (not gf.ct.scope.gc.stable(ctx["block"],block).all() or
            any(int(row[name]) != value for name,value in check.items())):
        raise ValueError("Cut crossed parent or changed roster")
    return dict(result,raw=ctx["raw"])


def assess(r,before,g,ctx,new):
    both = r.eligible & r.positive & ~before.tp & (g[r.x]!=g[r.y])
    def eligible(segments,select):
        b = segments["block"]
        good = np.isin(segments["regime"][b],select) & segments["intact"]
        return both & good[r.x] & good[r.y] & (b[r.x]==b[r.y])
    potential = eligible(ctx,[3])
    present = eligible(new,[1,2])
    if np.any(present & ~potential):
        raise ValueError("Added contact not in parent")
    raw = new["raw"][r.x]==new["raw"][r.y]
    for valid in (False,True):
        check = present & raw if valid else present
        available = potential & raw if valid else potential
        yield dict(endpoint=r.name,raw_support=valid,initial=int(available.sum()),
                   lost=int((available&~check).sum()),involved=len(np.unique(new["block"][r.x[check]])),
                   **gf.ct.scope.ceiling(r,before,check))


def run(ds,dest):
    gf.ct.ft.validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"inputs"):
        d = gf.ct.scope.ContextInput(ds)
        data,census,stamp = source(d)
        reference = Dataset(ds)
        if d.ids!=reference.ids or not np.array_equal(d.sp,reference.sp):
            raise ValueError("Changed gene order")
        orig,old,_ = data
        baseline = {r.name:Outcome(r,pairs=old["keys"]) if r.qfo else Outcome(r,groups=old["groups"])
                    for r in reference.refs}
        control = {(r["endpoint"],r["raw_support"]=="True"):int(r["available"])
                   for r in rows(HERE/"R543_bounds.tsv") if r["stratum"]=="above"}
    out = []
    for row in census:
        name = row["arm"]
        with timed(clock,name):
            ctx = segment(d,data,row)
            for r in reference.refs:
                for rec in assess(r,baseline[r.name],old["groups"],orig,ctx):
                    if rec["initial"]!=control[r.name,rec["raw_support"]]:
                        raise ValueError("Does not match R543 upper bound")
                    out.append(dict(arm=name,**rec))
    table(dest/"bounds.tsv",out)
    gf.ct.ft.validate()
    write(dest/"verified.json",dict(dataset=ds,job=os.environ["SLURM_JOB_ID"],clock=clock,
          code=digest(__file__),source=stamp,files={"bounds.tsv":digest(dest/"bounds.tsv")}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
