"""R565. Opportunity and raw consequences of marginalized event support."""
import os
import sys

import numpy as np

import context_margins as cm
import context_components as cc
from common import REC, digest, read, write, timed
from flow_capacity import ceiling
from reference import Dataset, contains
from report import table
from scores import Outcome, fragmentation, group_stats
from screen_combine import cache
from screen_inparalogs import addition

LEVELS = (.5,.9,.99)


def maximum(dup,loss):
    """Every split has a distinct duplication-plus-two-absences counterpart."""
    return 1./(1.+2.*dup*(1.-dup)*loss**2/(1.-loss**2))


def state(d,domain,tag=None):
    parent,prior = {"core":("R564a","R545"),"giant":("R564b","R558")}[domain]
    folder = REC/f"results/{tag or parent}-{d.name}"
    path = folder/"verified.json"
    data = read(path)
    if (data["code"]!=digest(cm.__file__) or data["engine"]!=digest(cm.model.__file__)
            or data["dataset"]!=d.name or data["domain"]!=domain
            or data["models"]!=[list(p) for p in cm.model.TURNOVER]
            or data["source"]!=digest(REC/f"results/{prior}-{d.name}/verified.json")
            or any(digest(folder/k)!=v for k,v in data["files"].items())):
        raise ValueError("Source evidence mismatch")
    signals = cache(d,tag or parent,"weights")
    return signals,digest(path)


def together(p,q,sp):
    if len(p["active"])!=len(sp) or len(q["active"])!=len(sp) or np.any(p["active"] & q["active"]):
        raise ValueError("Contexts must not overlap")
    for signals in (p,q):
        a,b = np.divmod(signals["keys"],len(sp))
        if (not np.all((a>=0) & (a<b) & (b<len(sp))) or np.any(sp[a]==sp[b])
                or not np.all(signals["active"][a] & signals["active"][b])
                or np.any(np.diff(signals["keys"])<=0)):
            raise ValueError("Bad topology roster")
    key = np.r_[p["keys"],q["keys"]]
    values = np.r_[p["weight"],q["weight"]]
    code = np.arange(len(key)) >= len(p["keys"])
    ii = np.argsort(key)
    upper = min(maximum(*pair) for pair in cm.model.TURNOVER)
    if (values.shape!=key.shape or not np.all((.5<=values)&(values<=upper+1e-8))
            or np.any(np.diff(key[ii])<=0)):
        raise ValueError("Invalid support")
    return key[ii],values[ii],code[ii]


def evaluate(d,old,keys,weights,giant):
    g,prior = old["groups"],old["keys"]
    bases = [Outcome(r,pairs=prior) if r.qfo else Outcome(r,groups=g) for r in d.refs]
    existing = contains(prior,keys)
    x,y = np.divmod(keys,d.n)
    if np.any(existing & (g[x]!=g[y])):
        raise ValueError("Original pairs must be nested")
    output = []
    for domain,which in (("core",~giant),("giant",giant),("combined",np.ones(len(keys),bool))):
        for cutoff in LEVELS:
            use = which & (weights>=cutoff)
            extra = keys[use & ~existing]
            new,joins = cc.grow(g,extra)
            stats = group_stats(new,d.sp)
            if not cc.stable(new,g).all() or stats["groups"]+joins!=len(np.unique(g)):
                raise ValueError("Unexpected source division")
            for r,before in zip(d.refs,bases,strict=True):
                after = addition(r,before,extra) if r.qfo else Outcome(r,groups=new)
                change = after.change(before)
                bound = ceiling(r,before,after.tp)
                if (change["lost_tp"] or change["removed_fp"] or change["added_tp"]!=bound["available"]
                        or bound["max_f1"] < after.score[2]-1e-12):
                    raise ValueError("Incorrect additive capacity")
                output.append(dict(domain=domain,threshold=cutoff,endpoint=r.name,joins=joins,
                        corroborated=int((use & existing).sum()),added=len(extra),
                        crossing=int((use & (g[x]!=g[y])).sum()),native=len(prior)+len(extra),
                        **stats,**fragmentation(r,new),**after.summary,**change,**bound))
    return output


def run(ds,dest):
    dest.mkdir()
    clock = {}
    with timed(clock,"read"):
        d = cm.ct.scope.ContextInput(ds)
        p,a = state(d,"core")
        q,b = state(d,"giant")
        old = cache(d,"R135","phy")
        features = together(p,q,d.sp)
    with timed(clock,"assess"):
        reference = Dataset(ds)
        if d.ids!=reference.ids or not np.array_equal(d.sp,reference.sp):
            raise ValueError("Unmatched data")
        out = evaluate(reference,old,*features)
        table(dest/"capacity.tsv",out)
    write(dest/"verified.json",dict(dataset=ds,job=os.environ["SLURM_JOB_ID"],clock=clock,
         sources=[a,b],code=digest(__file__),files={"capacity.tsv":digest(dest/"capacity.tsv")}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
