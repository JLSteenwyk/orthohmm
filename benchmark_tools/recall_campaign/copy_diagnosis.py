"""R296. Does a retained sister supply observable evidence against a mistaken join?"""
from collections import Counter,defaultdict
import os
import sys

import numpy as np

import history_strata as hs
from history_strata import trial,contains,rows
from common import REC,WORKING,digest,read,write,timed
from partial_review import source
from report import table


def adjacency(sp,pairs):
    match = defaultdict(set)
    x,y = np.divmod(pairs,len(sp))
    for i,j in zip(x,y,strict=True):
        match[i,sp[j]].add(j)
        match[j,sp[i]].add(i)
    return match


def look(sp,h):
    rows = []
    for gene in range(len(sp)):
        t = h.target[h.offsets[gene]:h.offsets[gene+1]]
        record = {int(sp[a]):a for a in t}
        if len(record)!=len(t):
            raise ValueError("Not leaders")
        rows.append(record)
    return rows


def classify(x,y,sp,primary,g,truth,leader):
    other = truth.get((x,sp[y]),set())-{y}
    region = ("source" if any(primary[t]==primary[y] for t in other) else
              "group" if any(g[t]==g[y] for t in other) else "outside" if other else "absent")
    target = leader[x].get(sp[y])
    choice = ("none" if target is None else "pair" if target==y else "alternative" if target in other
              else "inside_rival" if g[target]==g[y] else "outside_rival")
    return region,choice


def dissect(mode,sp,h,keys,categories,primary,g,truth,kind):
    supported = adjacency(sp,truth)
    winners = look(sp,h)
    left,right = np.divmod(keys,len(sp))
    within = primary[left]==primary[right]
    if (mode=="phy" and kind=="removed" and not within.all()) or (
            mode=="seq" and not (np.all(within) if kind=="removed" else not np.any(within))):
        raise ValueError("Unaccounted transition")
    index = defaultdict(set)
    copies = Counter(zip(primary,sp))
    for u,v in zip(g,primary):
        index[u].add(v)
    eligible = contains(truth,keys)
    bins = Counter()
    for key,x,y,same,positive in zip(keys,left,right,within,eligible,strict=True):
        feature = categories.get(key,"other_family")
        if mode=="seq":
            step = "split" if same else "join"
        else:
            step = "rooting" if same else "join"
        side = [classify(u,v,sp,primary,g,supported,winners) for u,v in ((x,y),(y,x))]
        region,leader = ["+".join(sorted(col)) for col in zip(*side)]
        ncopy = sum(copies[u,sp[v]]>1 for v,u in ((x,primary[x]),(y,primary[y])))
        arity = min(3,len(index[g[x]]))
        bins[mode,kind,step,bool(positive),feature,region,leader,ncopy,arity] += 1
    return bins


FIELDS = ("mode","action","mechanism","ortholog","event","alternatives","leaders","duplicated_ends","sources_capped3")


def one(stage,base,row):
    pre,arms,sp,lengths,h,truth = trial.simulated(row,stage,base)
    cp = base/f"{row['condition']}_{row['seed']}"/"seq/out"/WORKING/"high_sensitivity_checkpoint"
    ids = {k:i for i,k in enumerate((cp/"gene_names.txt").read_text().splitlines())}
    parent,stamp,classes = hs.history(row,stage,ids,truth)
    index = {key:group[1] for group,keys in classes.items() for key in keys}
    n = len(sp)
    for mode,(primary,can,control,native) in arms.items():
        plan = trial.rec.RecoveryPlan.prepare(sp,pre,can,lengths,h,phylogenetic=mode=="phy")
        g,_ = plan.recover(primary)
        if mode=="phy":
            extra = trial.extra_pairs(n,primary,g,sp,np.arange(n))
            calls = np.sort(np.r_[native,extra])
        else:
            g = trial.cores.separate_cores(g,sp,h)
            calls = trial.closure(g,sp)
        for name,f,t in (("added",control,calls),("removed",calls,control)):
            delta = t[~contains(f,t)]
            if not len(delta):
                continue
            bins = dissect(mode,sp,h,delta,index,primary,g,truth,name)
            if sum(bins.values())!=len(delta):
                raise ValueError("Incomplete attribution")
            for k,v in bins.items():
                yield dict(stage=stage,condition=row["condition"],parent=parent,seed=row["seed"],
                           **dict(zip(FIELDS,k,strict=True)),pairs=v,truth=stamp)


def verify(base,records):
    expected = Counter()
    counts = Counter()
    for r in rows(base/"cases.tsv"):
        for action in ("added","removed"):
            k = (r["stage"],r["condition"],int(r["seed"]),r["mode"],action,r["ortholog"],r["event"],r["truth"])
            expected[k] += int(r[action])
    for r in records:
        k = (r["stage"],r["condition"],int(r["seed"]),r["mode"],r["action"],str(r["ortholog"]),r["event"],r["truth"])
        counts[k] += r["pairs"]
    if +counts!=+expected:
        raise ValueError("Inconsistent R287")


def aggregate(records):
    fields = ("condition","mode","action","mechanism","ortholog")
    data = defaultdict(list)
    for r in records:
        for scope in ("all","event","alternatives","leaders","duplicated_ends","sources_capped3"):
            data[tuple(r[f] for f in fields)+(scope,str(r.get(scope,"all")))].append(r)
    for k,values in sorted(data.items()):
        yield dict(zip(fields+("scope","value"),k,strict=True),cases=len(values) and len({
                       (r["stage"],r["seed"]) for r in values}),pairs=sum(r["pairs"] for r in values))


def run(dest):
    hs.validate()
    base = REC/"results/R287-exposed"
    proof = source(base)
    if proof["source"]!=digest(hs.__file__):
        raise ValueError("Different events")
    dest.mkdir()
    clock,records = {},[]
    for stage,folder,r in trial.sim_cases():
        with timed(clock,f"{stage}_{r['condition']}_{r['seed']}"):
            records.extend(one(stage,folder,r))
    if len(clock)!=105:
        raise ValueError("Missing cases")
    verify(base,records)
    table(dest/"cases.tsv",records)
    table(dest/"totals.tsv",list(aggregate(records)))
    write(dest/"verified.json",dict(dataset="exposed",source=digest(__file__),job=os.environ["SLURM_JOB_ID"],
          parent=digest(base/"verified.json"),clock=clock,files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
