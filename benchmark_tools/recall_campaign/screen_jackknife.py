"""R249. Unstable pairs or associations should not force a complete source merge."""
import os
import sys
import time

import numpy as np

from flow_compatibility import merge
from screen_flow_witness import filters
from screen_combine import cache
from screen_islands import controls
from screen_outgroup import score
from reference import Dataset
from panel import rows
from common import REC,digest,write,read,timed
from stress_cli import validate
import site_jackknife as site


def unchanged(root):
    meta = read(root/"verified.json")
    if meta["pilot"] or meta["code"]!=digest(site.__file__):
        raise ValueError("Not the locked site-deletion experiment")
    file = root/"families.tsv"
    if digest(file)!=meta["files"]["families.tsv"]:
        raise ValueError("Changed manifest")
    seen = set()
    for row in rows(file):
        key = int(row["index"])
        if key in seen:
            raise ValueError("Repeated block")
        seen.add(key)
        for j in range(site.N):
            expected = row["raw_"+str(j)]
            path = root/"trees"/f"Family{key:07d}.{j}.nwk.gz"
            if (expected=="NA" and path.exists()) or (expected!="NA" and digest(path)!=expected):
                raise ValueError("Missing or altered site tree")
    if len(seen)!=meta["families"]:
        raise ValueError("Incomplete site repeats")


def agreement(g,keys,results):
    # Require all calls between a source pair on the *same* sampled columns.
    x,y = np.divmod(keys,len(g))
    a,b = g[x],g[y]
    if np.any(a==b):
        raise ValueError("Internal proposal")
    pair = np.minimum(a,b).astype(np.int64)*len(g)+np.maximum(a,b)
    unique,index = np.unique(pair,return_inverse=True)
    by_link = np.ones((len(unique),site.N),bool)
    np.logical_and.at(by_link,index,results)
    return by_link[index]


def conditions(g,site_calls,z,ev):
    keys = site_calls["keys"]
    chosen = z["local"][:,1]&z["tree"][:,1]
    if not np.array_equal(keys,z["keys"][chosen]):
        raise ValueError("Unrelated perturbation")
    j = np.searchsorted(ev["keys"],keys)
    if not np.array_equal(ev["keys"][j],keys):
        raise ValueError("Missing external witness")
    counts = ev["counts"][j]
    direct = counts[:,0]
    paired = next(mask for name,mask in filters(g,keys,counts) if name=="paired")
    mutual = direct==2
    third = counts[:,4]>0
    coherent = (counts[:,1]>counts[:,5]) & (counts[:,6]==0)
    protected = z["global_ok"][chosen,1]
    for kind in ("repeated","local","global_ok"):
        calls = site_calls[kind]
        n = calls.sum(axis=1)
        both = agreement(g,keys,calls).sum(axis=1)
        for cutoff in (3,4):
            for scope,valid in (("source",np.ones(len(keys),bool)),("block",protected)):
                hit = (n>=cutoff)&valid
                all_stable = (both>=cutoff)&valid
                for label,candidates in (("any",hit),("direct",hit&(direct>0)),("paired",hit&paired),
                      ("recip",hit&mutual),("triangle",hit&third),("consistent",hit&coherent),
                      ("whole",all_stable),("whole_leader",all_stable&(direct>0)),
                      ("double",hit&(paired|(third&coherent))),("corroborated",hit&(paired|coherent)),
                      ("wider",valid&(paired|((n>=cutoff)&(direct>0)&coherent))),
                      ("compatible",valid&(paired|((both>=cutoff)&(direct>0))))):
                    yield f"{kind}_{cutoff}_{scope}_{label}",keys[candidates]


def projections(g,s,z,ev):
    for label,keys in conditions(g,s,z,ev):
        t = time.monotonic(),time.process_time()
        new,kept,count = merge(g,keys)
        yield label,new,keys[kept],count,dict(wall_s=time.monotonic()-t[0],
                     cpu_s=time.process_time()-t[1],oversized=int((~kept).sum()))


def run(d,dest):
    validate()
    dest.mkdir()
    clock = {}
    root = REC/f"results/R248-{d.name}"
    with timed(clock,"input"):
        unchanged(root)
        src = cache(d,"R135","phy")
        control = controls(d)[-1]["phy"]
        s = cache(d,"R248","stability")
        z = cache(d,"R224","evidence")
        ev = cache(d,"R235","witness")
    with timed(clock,"score"):
        score(d,dest,src,control,projections(src["groups"],s,z,ev))
    write(dest/"verified.json",dict(dataset=d.name,job=os.environ["SLURM_JOB_ID"],
        clock=clock,code=digest(__file__),source=digest(root/"verified.json"),
        files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(Dataset(sys.argv[1]),REC/"results"/sys.argv[2])
