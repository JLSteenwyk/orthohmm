"""R301. Is the true retained alternative observable in significant-hit neighborhoods?"""
from collections import Counter,defaultdict
import os
import sys

import numpy as np

from copy_diagnosis import adjacency,look,trial,source,contains,rows
from common import REC,WORKING,digest,timed,write
from reference import by_group
from report import table


def neighbors(cp,n):
    q,t = (np.load(cp/("hit_"+k+".npy")) for k in ("queries","targets"))
    out = [set() for _ in range(n)]
    for x,y in zip(q,t,strict=True):
        if x!=y:
            out[x].add(y)
            out[y].add(x)
    return out


def nominations(x,y,sp,g,primary,old_members,new_members,leaders,hits):
    """Nominate y replacements without looking at any truth labels."""
    taxon = sp[y]
    def other(z):
        return {k for k in z if sp[k]==taxon and g[k]!=g[y]}
    def expand(z):
        return other({a for c in {g[k] for k in z} for a in new_members[c]})
    a,b = old_members[primary[x]],old_members[primary[y]]
    peers = new_members[g[y]]
    src = {k for v in a for k in leaders[v].values()}
    adjacent = {k for v in peers for k in hits[v]}
    by_leader = {k for v in peers for k in leaders[v].values()}
    nearest = other(leaders[x].values())
    self_match = other(leaders[y].values())
    return dict(leader=nearest,self_match=self_match,source=other(src),direct=other(hits[x]),
                within=other(hits[y]),side=other({u for i in b for u in hits[i]}),
                incident=other(adjacent),family_leader=expand(by_leader),family_direct=expand(adjacent),
                family_both=expand(adjacent|by_leader))


def assess(sp,g,primary,keys,leader,hits,truth):
    old = by_group(primary,range(len(sp)))
    new = by_group(g,range(len(sp)))
    target = adjacency(sp,truth)
    positive = contains(truth,keys)
    bins = defaultdict(Counter)
    for k,actual in zip(keys,positive,strict=True):
        x,y = divmod(k,len(g))
        if sp[x]==sp[y] or g[x]!=g[y] or primary[x]==primary[y]:
            raise ValueError("Not a cross-source join")
        left,right = [nominations(i,j,sp,g,primary,old,new,leader,hits) for i,j in ((x,y),(y,x))]
        for field in left:
            a,b = left[field],right[field]
            pa = bool(a & target.get((x,sp[y]),set()))
            pb = bool(b & target.get((y,sp[x]),set()))
            both = set((g[t] for t in a))&set((g[t] for t in b))
            bins[bool(actual),field].update(pairs=1,any_nomination=bool(a or b),
                  both_nominated=bool(a and b),shared_group=bool(both),alternatives=len(a)+len(b),
                  truth_any=pa or pb,truth_both=pa and pb,truth_one=pa!=pb)
    return bins


def one(base,row,stage):
    pre,arms,sp,lengths,h,truth = trial.simulated(row,stage,base)
    if "phy" not in arms:
        return
    primary,can,control,native = arms["phy"]
    plan = trial.rec.RecoveryPlan.prepare(sp,pre,can,lengths,h,phylogenetic=True)
    g,_ = plan.recover(primary)
    keys = np.sort(trial.extra_pairs(len(sp),primary,g,sp,np.arange(len(sp))))
    if contains(control,keys).any() or contains(native,keys).any() or np.any(np.diff(keys)<=0):
        raise ValueError("Not new joins")
    if not len(keys):
        return
    case = f"{row['condition']}_{row['seed']}"
    cp = base/case/"seq/out"/WORKING/"high_sensitivity_checkpoint"
    bins = assess(sp,g,primary,keys,look(sp,h),neighbors(cp,len(sp)),truth)
    for (approved,field),count in sorted(bins.items()):
        yield dict(stage=stage,condition=row["condition"],seed=int(row["seed"]),ortholog=approved,
                   evidence=field,**count)


def summarize(records,baseline):
    target = Counter()
    for r in rows(baseline/"cases.tsv"):
        if r["mode"]=="phy" and r["action"]=="added" and r["mechanism"]=="join":
            target[r["stage"],r["condition"],int(r["seed"]),r["ortholog"]=="True"] += int(r["pairs"])
    summaries = defaultdict(Counter)
    totals = defaultdict(Counter)
    for r in records:
        tag = r["evidence"]
        totals[tag][r["stage"],r["condition"],r["seed"],r["ortholog"]] += r["pairs"]
        summaries[r["condition"],r["ortholog"],tag].update(
            {k:v for k,v in r.items() if k not in ("stage","condition","seed","ortholog","evidence")})
    if len(totals)!=10 or any(target!=x for x in totals.values()):
        raise ValueError("Unaccounted joins")
    for (condition,valid,tag),z in sorted(summaries.items()):
        yield dict(condition=condition,ortholog=valid,evidence=tag,**z,
                   detection=z["truth_any"]/z["pairs"],trigger=z["any_nomination"]/z["pairs"])


def run(dest):
    from stress_cli import validate
    validate()
    base = REC/"results/R296-exposed"
    source(base)
    dest.mkdir()
    scores,clock = [],{}
    for stage,folder,row in trial.sim_cases():
        with timed(clock,f"{stage}_{row['condition']}_{row['seed']}"):
            scores.extend(one(folder,row,stage))
    if len(clock)!=105:
        raise ValueError("Missing cases")
    summaries = list(summarize(scores,base))
    candidates = [r["evidence"] for r in summaries if r["condition"]=="divergent_turnover"
                  and not r["ortholog"] and r["detection"]>=.5]
    table(dest/"cases.tsv",scores)
    table(dest/"summary.tsv",summaries)
    write(dest/"verified.json",dict(dataset="exposed",clock=clock,job=os.environ["SLURM_JOB_ID"],
        source=digest(__file__),prior=digest(base/"verified.json"),eligible=candidates,
        files={f.name:digest(f) for f in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
