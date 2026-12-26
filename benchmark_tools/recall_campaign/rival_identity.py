"""R357. Independent explicit coverage and membership checks for the R338 lock."""
from collections import defaultdict
import os
import sys
import numpy as np

import rival_stress as decision
from common import REC,digest,task_cpus,timed,write
from family_space import compact,edge_keys
from panel import rows
from partial_review import source
from reference import Dataset,contains
from report import table
from scores import Outcome
from screen_combine import cache
from screen_inparalogs import addition
from sim_replay import summary

real = decision.selected
method = real.method
veto = real.trial


def explicit(g,sp,pairs,z):
    n = len(g)
    choices = defaultdict(set)
    if len(pairs):
        for k in z["keys"][z["evalue"]<1e-4].tolist():
            a,b = divmod(k,n)
            choices[a,int(sp[b])].add(int(g[b]))
    edges,assigned = defaultdict(set),{}
    for key in pairs.tolist():
        a,b = divmod(key,n)
        x,y = int(g[a]),int(g[b])
        if (a>=b or sp[a]==sp[b] or assigned.setdefault(x,y)!=y or assigned.setdefault(y,x)!=x):
            raise ValueError("Not a one-to-one matching")
        if choices.get((a,int(sp[b])),set())<={y} and choices.get((b,int(sp[a])),set())<={x}:
            edges[min(x,y),max(x,y)].add((a,b))
    size = np.bincount(g)
    out,mergers = [],[]
    for (x,y),members in edges.items():
        if len({k for e in members for k in e})==size[x]+size[y]:
            out.extend(i*n+j for i,j in members)
            mergers.append((x,y))
    return np.array(sorted(out),np.int64),mergers


def compare(g,sp,items,z,calls):
    new,extra,joins,n = decision.decide(g,sp,items,z)
    (tag,info,pairs), = (x for x in items if x[0]==decision.BASE)
    target,sources = explicit(g,sp,pairs,z)
    keep = np.zeros(len(info["a"]),bool)
    if len(pairs):
        ordered = np.sort(pairs)
        best,actual = veto.competitors(g,sp,ordered,z)
        (_,keep,parser), = (v for v in veto.veto(g,ordered,best,actual) if v[0]=="observed:local")
        if not np.array_equal(parser,target):
            raise ValueError("Method mismatch")
    seen = set(zip(info["a"][keep],info["b"][keep]))
    if (joins!=len(sources) or set(sources)!=seen or not np.array_equal(extra,target)
       or np.any(contains(calls,target)) or np.any(new[target//len(g)]!=new[target%len(g)])):
        raise ValueError("Projection disagreement")
    return new,extra,dict(joins=joins,additions=len(extra),vetoes=n,proposals=len(pairs))


def check(r,observed):
    for k,v in observed.items():
        if float(r[k])!=v:
            raise ValueError(f"Mismatch on {k}: {r[k]} vs {v}")


def simulated(dest,clock):
    roster = REC/"results/R337-exposed"
    source(roster)
    source(veto.rivals.SOURCE)
    expected = {f"{r['stage']}_{r['condition']}_{r['seed']}":r for r in rows(roster/"cases.tsv")
                if r["experiment"]==decision.RULE}
    if len(expected)!=98:
        raise ValueError("Missing controls")
    result = []
    for stage,folder,row in veto.study.trial.sim_cases():
        case = f"{row['condition']}_{row['seed']}"
        tag = f"{stage}_{case}"
        if tag not in expected:
            continue
        with timed(clock,tag):
            _,arms,sp,length,_,truth = veto.study.trial.simulated(row,stage,folder)
            raw = dict(np.load(veto.rivals.SOURCE/(tag+".npz")))
            if not np.array_equal(sp,raw["sp"]) or not np.array_equal(arms["phy"][0],raw["primary"]):
                raise ValueError("Changed ordering")
            g,calls = raw["g"],raw["native"]
            items = []
            for base in real.BASES:
                pairs = raw[base]
                code,count = np.unique(edge_keys(g,*np.divmod(pairs,len(g))),return_counts=True)
                a,b = np.divmod(code,len(g))
                items.append((base,dict(a=a,b=b,n=count),pairs))
            db = veto.study.original.sequences(folder/case/"seq",length)
            pool,_,more,_ = method.nominees(db,sp,items,task_cpus(),widths=(5,))
            z = method.subset(raw,np.union1d(pool,more[5]),len(g))
            _,extra,account = compare(g,sp,items,z,calls)
            score = summary(np.sort(np.r_[calls,extra]),truth)
            check(expected.pop(tag),dict(**score,joins=account["joins"],additions=len(extra)))
            result.append(dict(case=tag,**account,**score))
    if expected:
        raise ValueError("Omitted cases")
    return result


def observed(name,dest,clock):
    roster = REC/f"results/R338-{name}"
    stamp = source(roster)
    if stamp["driver"]!=digest(real.__file__) or stamp["method"]!=method.provenance():
        raise ValueError("Prior implementation drift")
    expected = {r["endpoint"]:r for r in rows(roster/"scores.tsv") if r["experiment"]==decision.RULE}
    with timed(clock,"decision"):
        d = real.Input(name)
        control = cache(d,"R135","phy")
        calls,g = control["keys"],compact(control["groups"])
        items = list(real.probe.proposals(g,d.sp,cache(d,"R186","phy")))
        with np.load(roster/"hits.npz") as full:
            z = method.subset(full,np.union1d(full["pool"],full["contiguous"]),len(g))
        new,extra,account = compare(g,d.sp,items,z,calls)
        np.savez_compressed(dest/"placements.npz",original=g,final=new,extra=extra)
    with timed(clock,"score"):
        panel = Dataset(name)
        if panel.ids!=d.ids or not np.array_equal(panel.sp,d.sp):
            raise ValueError("Bad input")
        result = []
        for r in panel.refs:
            after = addition(r,Outcome(r,pairs=calls),extra) if r.qfo else Outcome(r,groups=new)
            check(expected.pop(r.name),dict(**after.summary,joins=account["joins"],extra_pairs=len(extra)))
            result.append(dict(case=r.name,**account,**after.summary))
        if expected:
            raise ValueError("Missing endpoint")
        return result


def run(name,dest):
    lock = decision.lock()
    dest.mkdir()
    clock = {}
    data = simulated(dest,clock) if name=="exposed" else observed(name,dest,clock)
    if decision.lock()!=lock:
        raise ValueError("Changed choice")
    table(dest/"scores.tsv",data)
    write(dest/"verified.json",dict(dataset=name,job=os.environ["SLURM_JOB_ID"],clock=clock,
        code=digest(__file__),lock=lock,files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
