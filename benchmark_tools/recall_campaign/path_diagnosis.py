"""R334. Trace residual errors of R332 through the complete event histories."""
from collections import Counter,defaultdict
import os
import sys

import numpy as np
import path_challenge as task
import copy_diagnosis as origin
from common import REC, WORKING, digest, timed, write
from family_space import edge_keys
from panel import rows
from partial_review import source
from reference import contains
from report import table

SUFFIXES = ("original","signal:direct:genes","competitive:direct:genes")
FEATURES = ("event","alternatives","prior","visible","same_species","support","outcome","primary_joins")


def make_neighbors(sp,cp,h):
    hits = defaultdict(set)
    for name,other in (("queries","targets"),("targets","queries")):
        x,y = (np.load(cp/("hit_"+k+".npy")) for k in (name,other))
        for a,b in zip(x,y,strict=True):
            hits[a].add(b)
    for a in range(len(sp)):
        for b in h.target[h.offsets[a]:h.offsets[a+1]]:
            hits[a].add(b)
            hits[b].add(a)
    return hits


def bins(keys,truth,sp,primary,g,witness,events):
    n = len(g)
    labels = origin.adjacency(sp,truth)
    x,y = np.divmod(keys,n)
    correct = contains(truth,keys)
    groups,where = np.unique(edge_keys(g,x,y),return_inverse=True)
    changes = Counter()
    owners = defaultdict(set)
    for p,q in zip(g,primary,strict=True):
        owners[p].add(q)
    positives = np.bincount(where[correct],minlength=len(groups))
    negatives = np.bincount(where[~correct],minlength=len(groups))
    repeated = Counter(zip(g,sp))
    for k,a,b,t,i in zip(keys,x,y,correct,where,strict=True):
        states = []
        prior = visible = peers = support = 0
        for u,v in ((a,b),(b,a)):
            other = labels.get((u,sp[v]),set())-{v}
            local = {w for w in other if g[w]==g[v]}
            states.append("inside" if local else "elsewhere" if other else "absent")
            prior+=int(bool(local))
            visible+=int(bool(witness[u]&other))
            peers+=int(bool(witness[v]&other))
            support+=int(repeated[g[v],sp[v]]>1)
        status = "mixed" if positives[i] and negatives[i] else "correct" if positives[i] else "error"
        joined = int(len(owners[g[a]])>1)+int(len(owners[g[b]])>1)
        event = events.get(k,(False,"other_family"))
        if bool(t)!=event[0]:
            raise ValueError("Unsampled history mismatch")
        changes[bool(t),event[1],"+".join(sorted(states)),prior,visible,peers,support,status,joined]+=1
    return changes


def chosen(label):
    return label.split(":",1)[1] in SUFFIXES


def one(stage,base,row,expected):
    trial = task.trial
    pre,arms,sp,lengths,h,truth = trial.simulated(row,stage,base)
    if "phy" not in arms:
        return
    root = base/f"{row['condition']}_{row['seed']}"/"seq"
    primary,can = arms["phy"][:2]
    plan = trial.rec.RecoveryPlan.prepare(sp,pre,can,lengths,h,phylogenetic=True)
    g = task.original.compact(plan.recover(primary)[0])
    issued = [(label,keys) for _,label,keys,n,calls in task.infer(pre,arms,sp,lengths,h,root)
              if chosen(label)]
    cp = root/"out"/WORKING/"high_sensitivity_checkpoint"
    witness = make_neighbors(sp,cp,h)
    ids = {v:i for i,v in enumerate((cp/"gene_names.txt").read_text().splitlines())}
    _,stamp,classes = origin.hs.history(row,stage,ids,truth)
    events = {key:tag[:2] for tag,keys in classes.items() for key in keys}
    for label,keys in issued:
        counts = bins(keys,truth,sp,primary,g,witness,events)
        received = tuple(sum(v for (positive,*_),v in counts.items() if positive==p) for p in (True,False))
        if received!=expected.pop((stage,row["condition"],int(row["seed"]),label)):
            raise ValueError("R332 not reproduced")
        for (correct,*attrs),number in counts.items():
            yield dict(stage=stage,condition=row["condition"],seed=row["seed"],stamp=stamp,
                       experiment=label,ortholog=correct,**dict(zip(FEATURES,attrs,strict=True)),pairs=number)


def run(dest):
    task.probe.validate()
    ref = REC/"results/R332-dev"
    stamp = source(ref)
    if stamp["code"]!=digest(task.__file__) or stamp["path"]!=digest(task.path.__file__):
        raise ValueError("Changes to R332")
    expected = {(r["stage"],r["condition"],int(r["seed"]),r["experiment"]):
                tuple(int(r[v]) for v in ("d_tp","d_fp")) for r in rows(ref/"cases.tsv") if chosen(r["experiment"])}
    if len(expected)!=98*9:
        raise ValueError("Missing checks")
    clock = {}
    dest.mkdir()
    cases = []
    for stage,base,row in task.trial.sim_cases():
        with timed(clock,f"{stage}_{row['condition']}_{row['seed']}"):
            cases.extend(one(stage,base,row,expected))
    if expected:
        raise ValueError("Unconsumed expected rows")
    totals = Counter()
    for r in cases:
        for k in FEATURES:
            totals[r["stage"],r["experiment"],r["ortholog"],k,r[k]]+=r["pairs"]
    table(dest/"cases.tsv",cases)
    table(dest/"totals.tsv",[dict(stage=s,experiment=e,ortholog=o,feature=k,level=v,pairs=n)
          for (s,e,o,k,v),n in sorted(totals.items())])
    write(dest/"verified.json",dict(dataset="exposed",job=os.environ["SLURM_JOB_ID"],clock=clock,
          source=digest(ref/"verified.json"),driver=digest(__file__),
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
