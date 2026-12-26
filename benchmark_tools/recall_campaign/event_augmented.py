"""R427. Apply the R424 local clock to original and alternative calls without re-dating the tree."""
import os
import sys

import numpy as np
import event_rates as model
from common import HERE,REC,digest,timed,write
from panel import rows
from partial_review import source
from reference import contains
from report import table
from screen_combine import cache

old = model.replay
POLICY = "weak90_d1"


def extend(tree,names,sp,guide,path,x,y):
    # R424 omitted duplication events. They can now be assessed, but still
    # cannot donate a rate at any other node.
    ids = {k:i for i,k in enumerate(names)}
    nodes = list(tree.preorder_node_iter())
    anc,stats,dist,*_ = model.geometry(tree,ids,sp)
    strict,links = model.neighborhood(nodes,ids,sp,guide)
    p,q = np.triu_indices(len(sp),1)
    scale = path[sp[p],sp[q]]
    good = (scale>0)&(dist[p,q]>0)
    u = anc[p[good],q[good]]
    estimates,counts = model.centers(u,dist[p[good],q[good]]/scale[good],len(nodes))
    usable = strict & (counts>0) & (stats[:,0]==0)
    at = anc[x,y]
    if np.any(at<0) or np.any(sp[x]==sp[y]):
        raise ValueError("Not a between-species hypothesis")
    nearby = np.zeros((len(nodes),3))
    whole = np.zeros(len(nodes))
    for i in np.unique(at):
        nearby[i] = model.background(i,links,usable,estimates)
        others = estimates[usable & (np.arange(len(nodes))!=i)]
        if len(others):
            whole[i] = np.median(others)
    observed,expected = dist[x,y],path[sp[x],sp[y]]
    adjusted = np.divide(observed,expected,out=np.full(len(at),-1.),where=expected>0)
    def relative(rate):
        return np.divide(adjusted,rate,out=np.full(len(at),-1.),where=(expected>0)&(rate>0))
    own = np.min(np.where(sp[:,None]==sp,dist,np.inf),axis=1)
    return dict(strict=strict[at]&(stats[at,0]==0),votes=nearby[at,1].astype(np.int32),
                local=relative(nearby[at,0]),global_rate=relative(whole[at]),
                inside=observed<np.minimum(own[x],own[y]),valid=(expected>0)&(nearby[at,0]>0))


def compute(tree,genes,names,sp,guide,path,base,keys):
    questions = np.union1d(base,keys)
    if len(questions)!=len(base)+len(keys):
        raise ValueError("Redundant or inconsistent proposals")
    a,b = np.divmod(questions,len(names))
    x,y = np.searchsorted(genes,a),np.searchsorted(genes,b)
    if (not np.array_equal(np.asarray(genes)[x],a) or
            not np.array_equal(np.asarray(genes)[y],b)):
        raise ValueError("Different tree leaves")
    info = extend(tree,[names[g] for g in genes],sp[genes],guide,path,x,y)
    return dict(keys=questions,old=contains(base,questions),**info)


def assemble(items):
    keys = np.concatenate([p["keys"] for p in items])
    sort = np.argsort(keys)
    if np.any(np.diff(keys[sort])<=0):
        raise ValueError("Duplicate prediction")
    return {k:np.concatenate([p[k] for p in items])[sort] for k in items[0]}


def verify(joined,existing,novel):
    prior = joined["old"]
    if not np.array_equal(joined["keys"][~prior],novel):
        raise ValueError("Changed resolved hypotheses")
    if any(not np.array_equal(joined[k][prior],existing[k]) for k in joined if k not in ("old","rbh","direct")):
        raise ValueError("Changed local rates")


def run(name,dest):
    old.model.prior.validate()
    dest.mkdir()
    clock,arm,links = {},[],{}
    with timed(clock,"input"):
        d = model.Input(name)
        names = list(d.ids)
        stamp,z = old.model.inputs(name)
        path = model.distances(d,z["lca"])
        depth = [0]*len(z["lca"])
        for v,children in reversed(old.model.postorder(z["lca"],len(path))):
            for c in children:
                depth[c] = depth[v]+1
        for k in ("R424","R406"):
            r, = (v for v in rows(HERE/f"{k}_jobs.tsv") if v["dataset"]==name)
            meta = source(REC/f"results/{k}-{name}",r["sha256"])
            if meta["input"]!=stamp or meta["code"]!=digest((model if k=="R424" else old).__file__):
                raise ValueError("Changed upstream protocol")
            links[k] = r["sha256"]
        expected = cache(d,"R424","rates")
        resolved = cache(d,"R406",POLICY)
        required = resolved["keys"][(resolved["flags"]==7)&~resolved["old"]]
    stats = []
    with timed(clock,"extend"):
        for entry,tree,ids,genes,base in old.forest(name,z,names,depth):
            if tree is None:
                continue
            calls,_ = old.solve.reconcile(tree,ids,z["sp"],z["lca"],depth,.9,1)
            keys,flags = old.flatten(calls,genes,d.n)
            novel = keys[(flags==7)&~contains(base,keys)]
            info = compute(tree,genes,names,z["sp"],z["lca"],path,base,novel)
            arm.append(info)
            stats.append(dict(source=entry["tag"],index=entry["index"],prior=len(base),new=len(novel),
                         supported=int((~info["old"] & info["valid"] & (info["votes"]>=3)).sum())))
    with timed(clock,"compare"):
        full = assemble(arm)
        verify(full,expected,required)
        full["rbh"] = contains(z["rbh"],full["keys"])
        full["direct"] = contains(z["keys"],full["keys"])
        table(dest/"layers.tsv",stats)
        np.savez_compressed(dest/"evidence.npz",**full)
    write(dest/"verified.json",dict(dataset=name,inputs=links,clock=clock,job=os.environ["SLURM_JOB_ID"],
        code=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
