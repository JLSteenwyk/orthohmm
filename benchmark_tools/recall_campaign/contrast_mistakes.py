"""R452. Explain every R449 addition, including incorrect within-origin links."""
from collections import defaultdict
import os
import sys
from types import SimpleNamespace

import numpy as np

import contrast_readback as audit
from common import HERE,REC,WORKING,PHY,digest,write,timed
from panel import rows
from partial_review import source
from reference import by_group,contains
from report import table
from simulate_combined import families


def scope(sp,lca,partners,x,y):
    m = lca[sp[x],sp[y]]
    def side(a,b):
        used = partners.get(a,[])
        competing = sum(sp[t]==sp[b] for t in used)
        parallel = {t for t in used if lca[sp[a],sp[t]]==m and lca[sp[b],sp[t]]!=m}
        closer = {t for t in used if lca[sp[a],sp[t]]!=m and lca[sp[b],sp[t]]==m}
        return competing,parallel,closer
    first,left,r = side(x,y)
    second,right,l = side(y,x)
    return dict(used=first+second,opposite=len(left)+len(right),same_side=len(l)+len(r),
                shared=len(l&left)+len(r&right),private=len(l-left)+len(r-right))


def details(stage,folder,row,calls):
    trial = audit.stage.trial
    model = audit.stage.proposal
    name,truth,*_ = trial.case_inputs(row,stage)
    pre,arms,sp,lengths,h,actual = trial.simulated(row,stage,folder)
    _,can,*_ = arms["phy"]
    root = folder/name/"phy"
    names = (root/"out"/WORKING/"high_sensitivity_checkpoint"/"gene_names.txt").read_text().splitlines()
    ids = {v:i for i,v in enumerate(names)}
    lca = model.mapping(SimpleNamespace(out=root/"out",root=root,ids=ids,sp=sp))
    ancestor = families(names,truth)
    parts = by_group(can,np.arange(len(can)))
    pairs = calls["extra"]
    x,y = np.divmod(pairs,len(names))
    a,b = np.divmod(calls["native"],len(names))
    partners = defaultdict(list)
    for u,v in zip(a,b):
        partners[u].append(v)
        partners[v].append(u)
    vote,other = model.predecessor.confirm(pairs,sp,h)
    correct = contains(actual,pairs)
    if np.any(other) or np.any(can[x]!=can[y]) or not np.array_equal(sp,calls["sp"]):
        raise ValueError("Contradicted or separated pair")
    out = []
    for i,(u,v) in enumerate(zip(x,y)):
        k = can[u]
        idx = np.array(parts[k])
        seq = model.predecessor.chars(root/"out"/PHY,f"Family{k:07d}.faa",idx,names)
        values = model.evaluate(seq,sp[idx],np.searchsorted(idx,[u]),np.searchsorted(idx,[v]))
        if not model.site_mask(values).all():
            raise ValueError("Unconfirmed site decision")
        count,_,_,shared,direct,allowed = values[0]
        out.append(dict(stage=stage,condition=row["condition"],seed=row["seed"],family=k,
                  key=pairs[i],copies=len(idx),taxa=len(np.unique(sp[idx])),leaders=vote[i],
                  rivals=int(count),sites=int(shared),direct=direct if count else None,
                  young=allowed if count else None,same_origin=ancestor[u]==ancestor[v],
                  correct=correct[i],**scope(sp,lca,partners,u,v)))
    return out


def run(dest):
    path = REC/"results/R449-standard"
    previous = REC/"results/R450-standard"
    for n,p in (("R449",path),("R450",previous)):
        job, = rows(HERE/f"{n}_jobs.tsv")
        source(p,job["sha256"])
    dest.mkdir()
    clock,links = {},[]
    scores = {r["case"]:r for r in rows(previous/"scores.tsv")}
    for label,folder,r in audit.stage.trial.sim_cases():
        name = f"{r['condition']}_{r['seed']}"
        if name not in scores:
            continue
        report = scores.pop(name)
        tp,fp = int(report["d_tp"]),int(report["d_fp"])
        if not (tp+fp):
            continue
        with timed(clock,name),np.load(path/(label+"_"+name+".npz")) as calls:
            panel = details(label,folder,r,calls)
            if len(panel)!=tp+fp or sum(row["correct"] for row in panel)!=tp:
                raise ValueError("Nonmatching set")
            links.extend(panel)
    if scores or len(links)!=71:
        raise ValueError("Incomplete audit")
    table(dest/"links.tsv",links)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],clock=clock,dataset="standard",
             code=digest(__file__),source=digest(previous/"verified.json"),
             files={"links.tsv":digest(dest/"links.tsv")}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
