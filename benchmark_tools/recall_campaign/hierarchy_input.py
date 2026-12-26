"""R400. Prepare a sparse HMM-hit graph over isolated copies; score optimistic reach only."""
import os
import sys

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

from common import HERE, REC, PHY, WORKING, digest, read, timed, write
from calibration_real import LABELS
from teacher_data import Input
from stress_cli import validate
from panel import rows
from partial_review import source
from reference import Dataset, contains, packed
from screen_bridge import get_hits
from screen_combine import cache
from screen_graft import mapping
from screen_inparalogs import addition
from flow_capacity import ceiling
from scores import Outcome
from teacher_votes import rival
from report import table


def coverage(d):
    membership = np.full(d.n,-1,np.int32)
    order,tree,inputs = [],[],{}
    for tag in LABELS[d.name]:
        entry, = (r for r in rows(HERE/(tag+"_jobs.tsv")) if r["dataset"]==d.name)
        inputs[tag] = entry["sha256"]
        root = REC/f"results/{tag}-{d.name}"
        check = source(root,inputs[tag])
        if check["stats"]["species_sha"]!=digest(d.out/PHY/"species_tree.rooted.nwk"):
            raise ValueError("Changed inference guide")
        with np.load(root/"calls.npz") as z:
            tree.append(z["pairs"])
        for record in read(root/"records.json"):
            if (not 2<=len(record)<=1000 or np.any(membership[record]>=0) or
                  len(set(d.pre[record]))!=1 or len(set(d.sp[record]))<2):
                raise ValueError("Invalid parent coverage")
            membership[record] = len(order)
            order.append(record)
    size = np.bincount(d.can)
    isolated = np.flatnonzero(size[d.can]==1)
    if np.any(size[d.can[membership>=0]]!=1):
        raise ValueError("Non-singleton")
    count = np.bincount(d.pre[isolated])
    eligible = isolated[(count[d.pre[isolated]]>=2)&(count[d.pre[isolated]]<=1000)]
    nsp = int(d.sp.max())+1
    represented = np.bincount(np.unique(d.pre[eligible].astype(np.int64)*nsp+d.sp[eligible])//nsp)
    valid = eligible[represented[d.pre[eligible]]>=2]
    if not np.array_equal(np.flatnonzero(membership>=0),valid):
        raise ValueError("Not all isolated sources")
    return membership, np.sort(np.concatenate(tree)), inputs


def hits(labels, q,t,s,chunk=1_000_000):
    n = len(labels)
    clean = []
    for start in range(0,len(q),chunk):
        x,y,v = (p[start:start+chunk] for p in (q,t,s))
        valid = (labels[x]>=0)&(labels[x]==labels[y])&(x!=y)&(v>0)
        clean.append((x[valid],y[valid],v[valid]))
    x,y,v = (np.concatenate(col) for col in zip(*clean,strict=True))
    if not np.isfinite(v).all():
        raise ValueError("Non-finite HMM score")
    keys = packed(x,y,n)
    ix = np.argsort(keys)
    keys,x,y,v = (a[ix] for a in (keys,x,y,v))
    if not len(keys):
        return keys, v, v
    at = np.r_[0,np.flatnonzero(np.diff(keys))+1]
    f = np.maximum.reduceat(np.where(x<y,v,0.),at)
    r = np.maximum.reduceat(np.where(y<x,v,0.),at)
    return keys[at],f,r


def extract(d, membership, tree, hit):
    keys,f,r = hits(membership,*hit)
    n = d.n
    a,b = np.divmod(keys,n)
    cross = d.sp[a]!=d.sp[b]
    x,y = a[cross],b[cross]
    weight = np.maximum(f[cross],r[cross])
    _,components = connected_components(csr_matrix((np.ones(len(x),np.int8),(x,y)),shape=(n,n)),directed=False)
    paired = keys[cross]
    if np.any(np.diff(tree)<=0) or np.any(components[x]!=components[y]):
        raise ValueError("Invalid evidence")
    rbh = paired[weight>rival(x,y,d.sp,weight)]
    return dict(membership=membership,tree=tree,keys=keys,forward=f,reverse=r,lca=mapping(d),
                components=components,rbh=rbh,sp=d.sp)


def optimistic(panel, data):
    prior = cache(panel,"R135","phy")
    fam,comp,sp = data["membership"],data["components"],data["sp"]
    keys = data["keys"]
    cross = sp[keys//panel.n]!=sp[keys%panel.n]
    raw = dict(direct=keys[cross], bidirectional=keys[cross&(data["forward"]>0)&(data["reverse"]>0)],
               mutual=data["rbh"], reconciled=data["tree"])
    for ref in panel.refs:
        if ref.qfo:
            baseline = Outcome(ref,pairs=prior["keys"])
        else:
            baseline = Outcome(ref,groups=prior["groups"])
        x,y = ref.x,ref.y
        scope = (fam[x]>=0)&(fam[x]==fam[y])
        feasible = scope&(sp[x]!=sp[y])
        observed = packed(x,y,panel.n)
        for label,eligible in (("parent",scope),("cross_species",feasible),
                               ("connected",feasible&(comp[x]==comp[y])),
                               *((k,contains(v,observed)) for k,v in raw.items())):
            result = ceiling(ref,baseline,eligible)
            row = dict(endpoint=ref.name,channel=label,actual_f1=baseline.score[2],**result)
            if ref.qfo and label in raw:
                offered = raw[label][~contains(prior["keys"],raw[label])]
                new = addition(ref,baseline,offered)
                if int((new.tp&~baseline.tp).sum())!=result["available"]:
                    raise ValueError("Incomplete coverage")
                row.update(**new.summary,**new.change(baseline))
            yield row


def run(name,dest):
    validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"inputs"):
        d = Input(name)
        d.checkpoint = d.out/WORKING/"high_sensitivity_checkpoint"
        labels,tree,proof = coverage(d)
    with timed(clock,"graph"):
        z = extract(d,labels,tree,get_hits(d))
        np.savez_compressed(dest/"graph.npz",**z)
        table(dest/"scope.tsv",[dict(genes=d.n,assigned=int((labels>=0).sum()),families=int(labels.max())+1,
            observed=len(z["keys"]),mutual=len(z["rbh"]),reconciled=len(tree))])
    with timed(clock,"capacities"):
        table(dest/"bounds.tsv", list(optimistic(Dataset(name),z)))
    write(dest/"verified.json",dict(dataset=name, job=os.environ["SLURM_JOB_ID"],clock=clock,
          inputs=proof,code=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
