"""R297. Opportunity without selecting individual blocks by their performance."""
from collections import defaultdict
import os
import sys

import numpy as np
import flow_trees as driver
from common import REC,digest,read,write,timed
from flow_capacity import ceiling
from flow_parts import sources,capped
from flow_score import corroborate,rec
from panel import rows
from reference import Dataset,by_group
from report import table
from scores import Outcome
from screen_combine import cache

MODES = ("H2","C2","G2","parent")


def tail(part,shattered,g,sp,lower,cap=1500):
    intact = sources(g,shattered,part)["intact"]
    keep,_ = capped(part,intact,sp,cap)
    size = np.bincount(part[keep],minlength=len(part))
    use = keep&(size[part]>lower)
    all_gene = np.bincount(g)[g]
    if not np.array_equal(all_gene[use],np.bincount(g[use])[g[use]]):
        raise ValueError("Incomplete source")
    return [tuple(sorted(t)) for t in by_group(part,np.flatnonzero(use)).values()
            if len(np.unique(g[t]))>=2]


def prepare(d,g,parts):
    records = defaultdict(list)
    for k in MODES:
        series = d.pre if k=="parent" else parts[k]
        for block in tail(series,parts["shattered"],g,d.sp,1000 if k=="parent" else 300):
            records[block].append(k)
    return sorted(records.items())


def register(plan,k,n,lengths):
    block = np.full(n,-1,np.int32)
    masses = []
    for i,(genes,tags) in enumerate(plan):
        if k not in tags:
            continue
        ix = list(genes)
        if (block[ix]>=0).any():
            raise ValueError("Overlapping blocks")
        block[ix] = i
        masses.append((len(ix),int(lengths[ix].sum()),int(lengths[ix].max())))
    return block,dict(blocks=len(masses),genes=int((block>=0).sum()),largest=max([r[0] for r in masses],default=0),
               residues=sum(r[1] for r in masses),longest=max([r[2] for r in masses],default=0),
               work=sum(r[0]*r[1] for r in masses))


def limits(d,g,prior,plan,lengths,h):
    blocks = {k:register(plan,k,d.n,lengths) for k in MODES}
    size = np.bincount(g)
    for r in Dataset(d.name).refs:
        start = Outcome(r,pairs=prior) if r.qfo else Outcome(r,groups=g)
        x,y = r.x,r.y
        ok = (g[x]!=g[y])&(size[g[x]]+size[g[y]]<=300)
        # A direct dual vote requires each endpoint to be the leader in the other taxon.
        vote = np.zeros(len(x),bool)
        vote[r.eligible] = (corroborate(d.sp,h,r.keys[r.eligible])>=0).all(axis=1)
        for k,(assignment,metrics) in blocks.items():
            inside = (assignment[x]>=0)&(assignment[x]==assignment[y])
            for name,mask in (("any",ok&inside),("dual",ok&inside&vote)):
                best = ceiling(r,start,mask)
                keep = mask&r.positive&~start.pred&r.eligible
                freq = np.bincount(assignment[x[keep]])
                yield dict(experiment=k,link=name,endpoint=r.name,**metrics,
                           affected=int((freq>0).sum()),peak=int(freq.max(initial=0)),**best)


def eligible():
    totals = defaultdict(list)
    for name in ("ob","three","qfo"):
        root = REC/f"results/R297-{name}"
        meta = read(root/"verified.json")
        if (meta["source"]!=digest(__file__) or meta["dataset"]!=name or
                any(digest(root/k)!=v for k,v in meta["files"].items())):
            raise ValueError("Unrecognized screen")
        for r in rows(root/"limits.tsv"):
            if r["link"]=="any":
                totals[r["experiment"]].append(float(r["max_gain"]))
    if set(totals)!=set(MODES) or any(len(v)!=5 for v in totals.values()):
        raise ValueError("Incomplete opportunities")
    return tuple(k for k in MODES if np.mean(totals[k])>=.002)


def run(name,dest):
    driver.validate()
    clock = {}
    dest.mkdir()
    with timed(clock,"load"):
        d = driver.Input(name)
        p = cache(d,"R201","prior")
        h = rec.Leaders(*(p[k] for k in ("offset","target","score","runner")))
        q = cache(d,"R135","phy")
        trace = REC/f"results/R003-{d.name}/trace.npz"
        if digest(trace)!=read(trace.parent/"verified.json")["trace"]:
            raise ValueError("Lengths changed")
        length = np.load(trace)["lengths"]
        parts = cache(d,"R218b","parts")
    with timed(clock,"assemble"):
        plan = prepare(d,q["groups"],parts)
        write(dest/"families.json",[(list(map(int,t)),v) for t,v in plan])
    with timed(clock,"capacity"):
        table(dest/"limits.tsv",list(limits(d,q["groups"],q["keys"],plan,length,h)))
    write(dest/"verified.json",dict(dataset=name,job=os.environ["SLURM_JOB_ID"],
          clock=clock,source=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
