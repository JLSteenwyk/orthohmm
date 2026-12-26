"""R286. Test new reconciled child-to-outgroup relationships after local duplication."""
import os
import sys
import time

import numpy as np

from branch_plan import allowed
from branch_ceiling import traits
from common import REC,digest,timed,write
from flow_compatibility import merge
from profile_reconcile import check
from reference import Dataset
from report import table
from screen_combine import cache
from screen_graft import mapping
from screen_islands import controls
from screen_outgroup import score
from stress_cli import validate


def links(g,sp,prior,lca,code,arm):
    n = len(g)
    field = arm["family"]
    valid = field>=0
    pairs = np.divmod(code,n)
    parents,child = pairs
    if (not np.all(np.isin(g,np.r_[parents,child])==valid)
            or not np.array_equal(np.unique(field[valid]),np.arange(len(code)))):
        raise ValueError("Different roster")
    owner = np.full(n,-1,int)
    owner[g[valid]] = field[valid]
    if (np.any(owner[parents]!=owner[child]) or np.unique(owner[parents]).size!=len(code)):
        raise ValueError("Misassigned roster")
    z = check(g,prior,arm)
    keep = z["cross"]&arm["tree"]
    keys = arm["keys"][keep]
    x,y = np.divmod(keys,n)
    outer = allowed(g,sp,traits(g,sp,lca),lca,code,x,y,True)
    index = field[x]
    hi = arm["high"][keep]
    def mark(mask):
        return np.bincount(index[mask],minlength=len(code))>0
    projected = mark(outer)
    intact = projected&~z["missing"]&~z["divided"]
    data = dict(intact=intact,exact=intact&~z["expanded"],clean=~mark(~outer),
                certain=mark(outer&hi),weak=mark(outer&~hi))
    record = dict(blocks=len(code),unsupported=int((~projected).sum()),
        missing=int(z["missing"].sum()),divided=int(z["divided"].sum()),
        expanded=int(z["expanded"].sum()),crossing=int(keep.sum()),outgroup=int(outer.sum()),
        intact=int(intact.sum()),consistent=int((intact&data["clean"]).sum()))
    return data,index[outer],keys[outer],record


def projections(g,data,index,keys):
    for label in ("intact","exact"):
        for clean in (False,True):
            ok = data[label].copy()
            if clean:
                ok &= data["clean"]
            for strength in ("all","any_high","only_high"):
                t = time.monotonic(),time.process_time()
                active = ok.copy()
                if strength!="all":
                    active &= data["certain"]
                if strength=="only_high":
                    active &= ~data["weak"]
                calls = keys[active[index]]
                new,valid,joins = merge(g,calls)
                if not valid.all() or joins!=int(active.sum()):
                    raise ValueError("Incomplete or conflicting projection")
                name = f"{label}_{'clean' if clean else 'open'}_{strength}"
                yield name,new,calls,joins,dict(wall_s=time.monotonic()-t[0],cpu_s=time.process_time()-t[1])


def run(d,dest):
    validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"source"):
        src = cache(d,"R135","phy")
        edges = cache(d,"R281a","edges")["A"]
        arm = cache(d,"R281","A")
        base = controls(d)[-1]["phy"]
        lca = mapping(d)
    with timed(clock,"cross"):
        data,index,keys,record = links(src["groups"],d.sp,src["keys"],lca,edges,arm)
        table(dest/"counts.tsv",[record])
    with timed(clock,"contrast"):
        score(d,dest,src,base,projections(src["groups"],data,index,keys))
    write(dest/"verified.json",dict(dataset=d.name,job=os.environ["SLURM_JOB_ID"],clock=clock,
          source=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(Dataset(sys.argv[1]),REC/"results"/sys.argv[2])
