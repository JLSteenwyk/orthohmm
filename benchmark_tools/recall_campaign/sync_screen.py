"""R619/620. Disallow copy conflicts, without weakening any established root."""
import os
import sys

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

import sync_conflict as sc
from common import HERE, REC, digest, read, timed, write
from panel import rows
from report import table

sr,ti = sc.reach,sc.ti


def complete(m,x,y):
    """Only unite complete components, including two-vertex components."""
    if (x<0).any() or (y>=m).any() or (x>=y).any():
        raise ValueError("Invalid group edge")
    graph = csr_matrix((np.ones(len(x),np.int32),(x,y)),shape=(m,m))
    if graph.nnz!=len(x):
        raise ValueError("Repeated source pair")
    _, label = connected_components(graph,directed=False)
    size = np.bincount(label)
    count = np.bincount(label[x],minlength=len(size))
    approved = count == size*(size-1)//2
    index = np.arange(m,dtype=np.int32)
    first = np.full(len(size),m,np.int32)
    np.minimum.at(first,label,index)
    return np.where(approved[label],first[label],index)


def versions(n, data):
    u,v = data["x"],data["y"]
    for label,mask in sc.guards(data).items():
        take = mask & data["best"]
        yield "pair."+label,sr.matched(n,u[take],v[take])
        yield "clique."+label,complete(n,u[mask],v[mask])


def inputs(ds):
    folder, proof = sr.prior("R618",ds)
    stamp = read(folder/"verified.json")
    if (stamp["program"]!=digest(sr.__file__) or stamp["code"]!=digest(sc.__file__)
            or stamp["parent"]!=digest(REC/f"results/R616-{ds}/verified.json")
            or any(stamp["pins"][mode]!=digest(REC/f"results/R135-{ds}/{mode}.npz")
                   for mode in ("seq","phy"))):
        raise ValueError("Updated contact input")
    return folder,proof


def compare(d,mode,src,owner,selected,current,baseline):
    g = src["g"]
    if (np.any((owner!=np.arange(len(owner))) & ~src["whole"])
            or np.any(~src["whole"][owner[owner!=np.arange(len(owner))]])):
        raise ValueError("Partial source in union")
    richness = src["richness"]
    after = np.bincount(owner,weights=richness,minlength=len(owner))
    if np.any(np.bincount(owner,minlength=len(owner))>1) and after.max()>int(d.sp.max())+1:
        raise ValueError("Too many taxa")
    return list(sr.pi.metrics(d,mode,g,owner,selected,current,baseline))


def verify(arm, prior):
    for item in arm:
        row = prior[item["endpoint"]]
        for k,v in item.items():
            if v is None:
                if row[k]!="NA":
                    raise ValueError("Expected missing field")
            elif str(v)!=row[k]:
                raise ValueError("Mismatch in "+k)


def select(report):
    eligible = [x for x in report if x["advance"]=="True"]
    if not eligible:
        return None
    best = min(eligible,key=lambda r:(-float(r["mean_F1"]),r["experiment"]))
    return best["experiment"]


def run(ds,dest,mode):
    ti.validate()
    clock, scores = {}, []
    dest.mkdir()
    with timed(clock,"inputs"):
        d = ti.Dataset(ds)
        originals, baseline = sr.setup(d)
        src, old, current = originals[mode]
        path, parent = inputs(ds)
        control = [v for v in rows(HERE/"R617_scores.tsv") if v["mode"]==mode]
    n = len(src["size"])
    for name in sr.sync.FLOORS:
        for i in range(3):
            label = name+str(i)
            with timed(clock,label):
                with np.load(path/f"{mode}_{label}.npz") as f:
                    data = dict(f)
                best = data["best"]
                owner = sr.matched(n,data["x"][best],data["y"][best])
                verify(compare(d,mode,src,owner,old,current,baseline),
                       {v["endpoint"]:v for v in control if v["experiment"]==label})
                for suffix,owner in versions(n,data):
                    for row in compare(d,mode,src,owner,old,current,baseline):
                        scores.append(dict(experiment=label+"."+suffix,**row))
    if len(scores)!=48*len(d.refs) or len({r["experiment"] for r in scores})!=48:
        raise ValueError("Incomplete grid")
    table(dest/"scores.tsv",scores)
    ti.validate()
    write(dest/"verified.json",dict(dataset=ds,clock=clock,job=os.environ["SLURM_JOB_ID"],
          code=digest(__file__),parent=parent,control=digest(HERE/"R617_scores.tsv"),
          metric=digest(sr.pi.__file__),files={"scores.tsv":digest(dest/"scores.tsv")}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2],sys.argv[3])
