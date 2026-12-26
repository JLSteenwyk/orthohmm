"""R292. Reconstruct C+N without reference labels and require exact prior decisions."""
import os
from pathlib import Path
import sys

import numpy as np
import copy_method as cm
from common import HERE,REC,WORKING,digest,read,task_cpus,timed,write
from flow_compatibility import compatible,merge
from flow_score import corroborate
from large_corners import additions
from panel import rows
from reference import Dataset
from report import table
from scores import Outcome,group_stats
from screen_combine import cache
from screen_graft import mapping


def internal_graph(path,ids,pre,active):
    """Only materialize input edges connecting two eligible genes in the same parent."""
    allowed = {k:v for k,v in ids.items() if active[v]}
    a,b,w = [],[],[]
    with path.open() as f:
        for row in f:
            x,y,s = row.split()
            i = allowed.get(x)
            j = allowed.get(y)
            if i is not None and j is not None and i!=j and pre[i]==pre[j]:
                a.append(i)
                b.append(j)
                w.append(float(s))
    if not a:
        return None
    return cm.flow.collapse([cm.flow.local_edges(pre,active,np.array(a),np.array(b),np.array(w))],len(pre))


def agree(x,y,what):
    if not np.array_equal(x,y):
        raise ValueError((what,np.shape(x),np.shape(y)))


def partition(d,g,h,folder,expected=None):
    active = (np.bincount(d.can)[d.can]==1)&(np.bincount(d.pre)[d.pre]>1)
    details = dict(active=int(active.sum()),H=0,G=0,blocks=0)
    if expected is not None:
        agree(active,expected["shattered"],"active")
    if not active.any():
        return [],details
    path = d.out/WORKING/"orthohmm_edges.txt"
    graph = internal_graph(path,d.ids,d.pre,active)
    if graph is None:
        if expected is not None:
            raise ValueError("Missing real graph")
        return [],details
    details["G"] = len(graph[0])
    x = np.repeat(np.arange(d.n,dtype=np.int32),np.diff(h.offsets))
    y = h.target
    if not (active[x]&active[y]&(d.pre[x]==d.pre[y])&(x!=y)).any():
        if expected is not None:
            raise ValueError("Missing leaders")
        return [],details
    prior = dict(offset=h.offsets,target=h.target,score=h.score,runner=h.runner_up)
    leaders = cm.flow.leaders(d.pre,active,prior)
    details["H"] = len(leaders[0])
    if expected is not None:
        base = REC/f"results/R001-{d.name}"
        check = cm.flow.network(d.pre,active,base,read(base/"replay.json")["files"])
        for field,v,w in zip(("source","target","weight"),graph,check,strict=True):
            agree(v,w,field)
    binary = Path(os.environ["MCL_BIN"])
    if digest(binary)!=read(REC/"results/R218b-qfo/verified.json")["binary"]:
        raise ValueError("Different MCL")
    parts = {}
    for key,network in (("G2",graph),("H2",leaders)):
        parts[key] = cm.sharding.partition(binary,network,d.pre,active,folder/key,
                                          task_cpus(),8,2.)
    parts["C2"] = cm.flow.intersection(parts["G2"],parts["H2"])
    if expected is not None:
        for k,part in parts.items():
            agree(part,expected[k],k)
    plan = [(t,["C2"]) for t,_ in cm.roster(g,active,parts["C2"],d.sp)]
    details["blocks"] = len(plan)
    return plan,details


def decide(g,prior,sp,h,tree,lca):
    blocked,within = cm.blocked_roots(g,prior)
    calls = np.empty(0,np.int64)
    if tree is not None:
        ok = compatible(g,within,tree)[1]
        valid = tree["keys"][ok]
        calls = valid[(corroborate(sp,h,valid)>=0).all(axis=1)]
        calls = cm.protect(g,blocked,calls)
    pred,keep,joins = merge(g,calls)
    options,detail = additions(g,sp,prior,calls[keep],lca)
    arms = dict(C=options["W"],N=options["N"],CN=options["WN"])
    final = np.sort(np.r_[prior,arms["CN"]])
    a,b = np.divmod(arms["CN"],len(sp))
    if (np.any(np.diff(final)<=0) or np.any(a>=b) or np.any(sp[a]==sp[b])
            or np.any(pred[a]!=pred[b]) or len(np.unique(g))-len(np.unique(pred))!=joins):
        raise ValueError("Inconsistent additions")
    return pred,arms,dict(joins=joins,excluded=int((~keep).sum()),
                          **{"corner_"+k:v for k,v in detail.items()})


def audit(d,g,prior,pred,arms):
    prior_c = cache(d,"R272","arms")["C"]
    prev,ok,_ = merge(g,prior_c)
    agree(pred,prev,"membership")
    agree(arms["C"],prior_c[ok],"external")
    agree(arms["N"],cache(d,"R276","new")["N"],"internal")
    checks = {r["endpoint"]:r for r in rows(HERE/"R276_scores.tsv")
              if r["dataset"]==d.name and r["experiment"]=="C+N"}
    pairs = np.sort(np.r_[prior,arms["CN"]])
    stats = group_stats(pred,d.sp)
    out = []
    for ref in Dataset(d.name).refs:
        result = Outcome(ref,pairs=pairs) if ref.qfo else Outcome(ref,groups=pred)
        r = checks[ref.name]
        for k,v in dict(**result.summary,**stats,native=len(pairs)).items():
            if k in ("tp","fp","fn","precision","recall","f1","groups","native","cross_pairs","singletons"):
                if v!=float(r[k]):
                    raise ValueError((ref.name,k,v,r[k]))
        out.append(dict(endpoint=ref.name,**result.summary))
    if len(out)!=len(checks):
        raise ValueError("Missed reference")
    return out


def run(name,dest):
    cm.driver.validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"inputs"):
        d = cm.driver.Input(name)
        s = cache(d,"R135","phy")
        g,prior = s["groups"],s["keys"]
        p = cache(d,"R201","prior")
        h = cm.trial.rec.evidence.Leaders(*(p[k] for k in ("offset","target","score","runner")))
        lca = mapping(d)
    with timed(clock,"graph"):
        plan,stats = partition(d,g,h,dest,cache(d,"R218b","parts"))
        base = REC/f"results/R223-{name}"
        path = base/"inputs.json"
        if digest(path)!=read(base/"verified.json")["files"][path.name]:
            raise ValueError("Changed trees")
        expected = [tuple(t) for t,v in read(path)["records"] if "C2" in v]
        if [t for t,_ in plan]!=expected:
            raise ValueError("Different families")
        tree = cache(d,"R223","C2")
    with timed(clock,"calls"):
        pred,arms,details = decide(g,prior,d.sp,h,tree,lca)
        np.savez_compressed(dest/"projection.npz",groups=pred,**arms)
    with timed(clock,"readback"):
        table(dest/"scores.tsv",audit(d,g,prior,pred,arms))
        table(dest/"checks.tsv",[dict(**stats,**details,**{k+"_calls":len(v) for k,v in arms.items()})])
    write(dest/"verified.json",dict(dataset=name,clock=clock,source=digest(__file__),
            binary=digest(os.environ["MCL_BIN"]),job=os.environ["SLURM_JOB_ID"],
            files={p.name:digest(p) for p in dest.iterdir() if p.is_file()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
