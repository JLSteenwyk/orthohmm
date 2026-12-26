"""R352. Delete entire loci on both sides of each HMM comparison for sensitivity analysis."""
import os
import sys
import numpy as np

import guide_distance as method
from common import REC,digest,read,timed,write
from marker_reach import load,locate
from panel import rows
from partial_review import source,topology
from report import table
from simulate_combined import families

SOURCE = REC/"results/R348-exposed"


def alternatives(raw,sp,loci,scale):
    """Only the winner locus can affect a maximum when one locus is omitted."""
    n = len(sp)
    m = int(sp.max())+1
    if (raw.shape!=(n,n) or len(loci)!=n or len(scale)!=n or min(scale)<=0 or
            any(len(set(loci[sp==i]))<2 for i in range(m))):
        raise ValueError("Deletion would disconnect a taxon or matrix")
    first = np.empty((n,m),float)
    second = np.empty_like(first)
    tag = np.empty((n,m),np.int64)
    for j in range(m):
        hit = np.flatnonzero(sp==j)
        v = raw[:,hit]
        which = v.argmax(axis=1)
        first[:,j] = v[np.arange(n),which]/scale
        tag[:,j] = loci[hit[which]]
        v[loci[hit]==tag[:,j,None]] = 0
        second[:,j] = v.max(axis=1)/scale
    return np.minimum(first,1.),np.minimum(second,1.),tag


def distances(first,second,tag,sp,loci,drop):
    keep = loci!=drop
    values = np.where(tag[keep]==drop,second[keep],first[keep])
    means = np.stack([values[sp[keep]==j].mean(axis=0) for j in range(first.shape[1])])
    d = 1-(means+means.T)/2
    np.fill_diagonal(d,0)
    return d


def evaluate(r,folder,dest):
    key = r["case"]
    work = dest/key
    work.mkdir()
    stamp = source(folder)
    p = folder/(key+".npz")
    root,status = locate(r["stage"],key)
    _,_,_,_,taxa,names,sp,_,identity = load(root)
    if (stamp["code"]!=digest(method.matrix.__file__) or identity!=r["source"]
        or status["status"]=="complete" or digest(p)!=r["sha256"]):
        raise ValueError("Changed source")
    full = SOURCE/key
    with np.load(full/"vectors.npz") as ref,np.load(p) as z:
        labels = ref["labels"].tolist()
        order = ref["order"]
        if not (np.array_equal(sp,z["sp"]) and np.array_equal(sp,ref["sp"]) and set(labels)==set(taxa)):
            raise ValueError("Mapping")
        observed = z["observed"]
        scale = observed.diagonal().astype(float)
        sparse = np.zeros_like(observed)
        x,y = z["x"],z["y"]
        sparse[x,y] = observed[x,y]
        truth = method.guide.truth_path(r).parents[3]/"prepared"/key/"truth.json"
        loci = families(names,read(truth))
        for kind,raw in (("observed",observed),("sparse",sparse)):
            base = full/f"{kind}_query_linear.nwk"
            f,s,t = alternatives(raw,sp,loci,scale)
            if not np.array_equal(f,ref[kind][1]):
                raise ValueError("Maxima changed")
            method.build(distances(f,s,t,sp,loci,-1),labels,order,work/(kind+"_full.nwk"))
            if digest(base)!=digest(work/(kind+"_full.nwk")):
                raise ValueError("Reference estimate changed")
            for drop in np.unique(loci):
                path = work/f"{kind}_{drop}.nwk"
                method.build(distances(f,s,t,sp,loci,drop),labels,order,path)
                a = topology(base,path)
                b = topology(full/"truth.nwk",path)
                yield dict(case=key,stage=r["stage"],taxa=len(taxa),kind=kind,locus=drop,
                           removed=int((loci==drop).sum()),agreement=a["split_recall"],
                           clades=a["clade_recall"],stable=a["topology_gate"],
                           split_recall=b["split_recall"],clade_recall=b["clade_recall"],
                           eligible=b["topology_gate"],tree=a["estimated_tree"])


def summarize(lines):
    for r in lines:
        for kind in ("observed","sparse"):
            z = [v for v in r if v["kind"]==kind]
            worst = min(z,key=lambda a:a["agreement"])
            out = {k:worst[k] for k in ("case","stage","taxa","kind")}
            for field in ("agreement","clades","split_recall","clade_recall"):
                out["min_"+field] = min(t[field] for t in z)
                out["mean_"+field] = float(np.mean([t[field] for t in z]))
            yield dict(**out,loci=len(z),unstable=sum(not a["stable"] for a in z),
                       below_truth=sum(not a["eligible"] for a in z),worst=worst["locus"])


def run(dest,i):
    method.matrix.validate()
    meta = source(SOURCE)
    if meta["code"]!=digest(method.__file__) or i not in range(method.matrix.SHARDS):
        raise ValueError("Wrong estimate")
    folder = REC/f"results/R347b-p{i}"
    if meta["parents"][folder.name]!=digest(folder/"verified.json"):
        raise ValueError("Source changed")
    dest.mkdir()
    clock,records = {},[]
    for r in rows(folder/"inventory.tsv"):
        with timed(clock,r["case"]):
            records.append(list(evaluate(r,folder,dest)))
    table(dest/"summary.tsv",list(summarize(records)))
    table(dest/"folds.tsv",[v for group in records for v in group])
    write(dest/"verified.json",dict(dataset=f"p{i}",job=os.environ["SLURM_JOB_ID"],clock=clock,
          parent=digest(SOURCE/"verified.json"),code=digest(__file__),
          files={p.name:digest(p) for p in dest.glob("*.tsv")}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1],int(sys.argv[2]))
