"""R247. Stability to uncertain edge rooting on previously compatible calls."""
import os
import sys
import time

import numpy as np

from flow_compatibility import merge, anchored
from root_sensitivity import SETS
from screen_combine import cache
from screen_outgroup import score
from screen_islands import controls
from reference import Dataset
from common import REC,digest,read,timed,write
from stress_cli import validate


def repeat(votes,accepted):
    """Agreement across independent leaf sets, not multiple names for the same tree."""
    if np.any(accepted&(votes<=0)):
        raise ValueError("Missing context identity")
    high = np.where(accepted,votes,0).max(axis=1)
    return (accepted&(votes<high[:,None])).any(axis=1)


def rules(g,z,roots):
    keys = roots["keys"]
    rows = np.searchsorted(z["keys"],keys)
    active = roots["active"]
    if (not np.array_equal(z["keys"][rows],keys) or
            not np.array_equal((z["local"]&z["tree"])[rows],active)):
        raise ValueError("Inconsistent tree proposal")
    votes = z["votes"][rows]
    global_ok = z["global_ok"][rows]
    h = z["margin"][rows]
    mutual = h.min(axis=1)>0
    direct = h.max(axis=1)>0
    parent = z["parent"][rows]
    for k,scope in enumerate(SETS):
        for j,kind in enumerate(("strict","overlap")):
            a = roots["support"][:,:,k+j*len(SETS)]
            b = roots["denominator"][:,:,k]
            agree = active&(a==b)
            for prefix,allowed in (("source",active),("block",active&global_ok)):
                ok = agree&allowed
                some = ok.any(axis=1)
                all_agree = some & (~allowed|agree).all(axis=1)
                has_two = repeat(votes,ok)
                anchor = np.zeros(len(keys),bool)
                anchor[some] = anchored(g,keys[some])
                for tag,keep in (("consensus",all_agree),("multiple",has_two),
                     ("clock",all_agree&parent),("two",all_agree&anchor),
                     ("single",all_agree&direct),("dual",all_agree&mutual),
                     ("H",ok[:,1]),("H_anchor",ok[:,1]&direct),
                     ("H_strict",ok[:,1]&mutual),("replicated",all_agree&(has_two|mutual)),
                     ("confidence",all_agree&((has_two&direct)|mutual))):
                    yield "_".join((prefix,scope,kind,tag)), keys[keep]


def projections(g,z,roots):
    for name,keys in rules(g,z,roots):
        t = time.monotonic(),time.process_time()
        new,kept,joins = merge(g,keys)
        yield name,new,keys[kept],joins,dict(wall_s=time.monotonic()-t[0],
                    cpu_s=time.process_time()-t[1],oversized=int((~kept).sum()))


def run(d,dest):
    validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"load"):
        src = cache(d,"R135","phy")
        control = controls(d)[-1]["phy"]
        evidence = cache(d,"R224","evidence")
        roots = cache(d,"R246b","roots")
        receipt = REC/f"results/R246b-{d.name}/verified.json"
        if read(receipt)["origin"]!=digest(REC/f"results/R224-{d.name}/verified.json"):
            raise ValueError("Unrelated roots")
    with timed(clock,"score"):
        score(d,dest,src,control,projections(src["groups"],evidence,roots))
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=d.name,
          code=digest(__file__),source=digest(receipt),clock=clock,
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(Dataset(sys.argv[1]),REC/"results"/sys.argv[2])
