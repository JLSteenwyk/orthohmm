"""R566/569. Global support rules for probabilistic event projections; research only."""
import os
import sys
import time

import numpy as np

import margin_extended as me
from common import REC, digest, read, timed, write
from context_score import hit_count
from panel import rows, ENDPOINTS
from report import table
from root_challenge_trees import check_prior
from screen_islands import controls

mc = me.mc


def permitted(roster,extended):
    summary = [v for v in roster if v["domain"]=="combined" and float(v["threshold"])==.5]
    if (len(summary)!=len(ENDPOINTS) or {v["endpoint"] for v in summary}!=set(ENDPOINTS)
            or not all(0<=float(v["max_gain"])<=1 for v in summary)):
        raise ValueError("Incomplete projection roster")
    eligible = sum(float(v["max_gain"]) for v in summary)/len(ENDPOINTS)>=.002
    return eligible and (not extended or any(int(v["further_added"])>0 for v in summary))


def all_covered(g,x,y):
    """Each gene on each side of a contact must support that particular partner."""
    n = len(g)
    lo,hi = np.minimum(g[x],g[y]),np.maximum(g[x],g[y])
    if np.any(lo==hi):
        raise ValueError("Not distinct sources")
    identifier,back = np.unique(lo.astype(np.int64)*n+hi,return_inverse=True)
    directed = np.r_[back.astype(np.int64)*n+x,back.astype(np.int64)*n+y]
    distinct = np.bincount(np.unique(directed)//n,minlength=len(identifier))
    sizes = np.bincount(g)
    p,q = np.divmod(identifier,n)
    return (distinct==sizes[p]+sizes[q])[back]


def old_supported(g,prior,signal):
    count = check_prior(g,prior)
    kept = mc.contains(signal,prior)
    accepted = np.bincount(g[prior[kept]//len(g)],minlength=len(count))
    if np.any(accepted>count):
        raise ValueError("Prior duplication")
    return (count==accepted)[g]


def proposals(g,keys,weights,guarded,hit,supported):
    a,b = np.divmod(keys,len(g))
    within = g[a]==g[b]
    retained = supported[a]&supported[b]
    for level in (50,90):
        for test,mask in (("none",np.ones(len(keys),bool)),("one",hit>=1),("both",hit==2),
                          ("guarded",guarded),("guarded_one",guarded & (hit>=1))):
            start,cpu = time.monotonic(),time.process_time()
            take = mask & (weights>=level/100)
            full = within.copy()
            use = take & ~within
            full[use] = all_covered(g,a[use],b[use])
            effort = dict(mask_s=time.monotonic()-start,mask_cpu_s=time.process_time()-cpu)
            for kind,scope in (("within",within),("all",True),
                               ("retained",within|retained),("covered",full)):
                start,cpu = time.monotonic(),time.process_time()
                extra = keys[take&scope]
                new,count = mc.cc.grow(g,extra)
                yield f"{level}.{test}.{kind}",new,extra,dict(joins=count,**effort,
                    union_s=time.monotonic()-start,union_cpu_s=time.process_time()-cpu)


def corroboration(d):
    w = []
    for run in ("R544b","R544c"):
        src = REC/f"results/{run}-{d.name}/verified.json"
        if digest(src)!=read(REC/f"results/R545-{d.name}/verified.json")["trees"][run]:
            raise ValueError("Changed guarded source")
        w.append(mc.cache(d,run,"global")["keys"])
    z = mc.cache(d,"R558","total")
    w.append(z["keys"][(z["tags"]&2)>0])
    keys = np.sort(np.concatenate(w))
    if np.any(np.diff(keys)<=0):
        raise ValueError("Repeated guard")
    return keys


def run(ds,dest,tag):
    if tag not in {"R565","R568"}:
        raise ValueError("Incorrect screening stage")
    extended = tag=="R568"
    ledger = {k:me.ledger(k,tag) for k in ("ob","three","qfo")}
    if not permitted([r for x,_,_ in ledger.values() for r in x],extended):
        raise ValueError("Insufficient capacity")
    clock = {}
    dest.mkdir()
    with timed(clock,"input"):
        d = mc.cm.ct.scope.ContextInput(ds)
        loader = me.checked if extended else mc.state
        p,a = loader(d,"core")
        q,b = loader(d,"giant")
        original,sources,_ = ledger[ds]
        if [a,b]!=sources:
            raise ValueError("Different eligibility signals")
        old = mc.cache(d,"R135","phy")
        g,prior = old["groups"],old["keys"]
        all_keys,w,_ = mc.together(p,q,d.sp)
        extra = ~mc.contains(prior,all_keys)
        keys,weights = all_keys[extra],w[extra]
        supported = old_supported(g,prior,all_keys)
        x,y = np.divmod(keys,d.n)
        strong = hit_count(x,y,mc.cache(d,"R201","prior"),d.n)
        guard = mc.contains(corroboration(d),keys)
        reference = mc.Dataset(ds)
        if reference.ids!=d.ids or not np.array_equal(reference.sp,d.sp):
            raise ValueError("Mismatched gene identifiers")
        bases = [mc.Outcome(r,pairs=prior) if r.qfo else mc.Outcome(r,groups=g) for r in reference.refs]
        controls_by_mode = controls(reference)[-1]["phy"]
    with timed(clock,"assess"):
        result = []
        for name,new,add,costs in proposals(g,keys,weights,guard,strong,supported):
            if not mc.cc.stable(new,g).all() or np.any(new[add//d.n]!=new[add%d.n]):
                raise ValueError("Incorrect projection")
            stats = mc.group_stats(new,d.sp)
            for r,before,control in zip(reference.refs,bases,controls_by_mode,strict=True):
                after = mc.addition(r,before,add) if r.qfo else mc.Outcome(r,groups=new)
                delta = after.change(before)
                if delta["lost_tp"] or delta["removed_fp"]:
                    raise ValueError("Not additive")
                if name.endswith(".none.all"):
                    row, = (v for v in original if v["domain"]=="combined" and v["endpoint"]==r.name
                            and float(v["threshold"])==int(name.split(".")[0])/100)
                    if (int(row["added"])!=len(add) or any(after.summary[k]!=float(row[k])
                            for k in ("tp","fp","fn","precision","recall","f1"))):
                        raise ValueError("Liberal controls changed")
                result.append(dict(experiment=name,mode="phy",endpoint=r.name,**after.summary,
                        **stats,**after.change(control),**mc.fragmentation(r,new),**costs,
                        native=len(prior)+len(add),extra_pairs=len(add),
                        **{"vs_selected_"+k:v for k,v in delta.items()}))
        if len(result)!=40*len(reference.refs):
            raise ValueError("Incomplete policy panel")
        table(dest/"scores.tsv",result)
    write(dest/"verified.json",dict(dataset=ds,job=os.environ["SLURM_JOB_ID"],clock=clock,code=digest(__file__),
          tag=tag,ledgers={k:stamp for k,(_,_,stamp) in ledger.items()},
          leaders=digest(REC/f"results/R201-{ds}/prior.npz"),
          files={"scores.tsv":digest(dest/"scores.tsv")}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2],sys.argv[3])
