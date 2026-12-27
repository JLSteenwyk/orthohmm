"""R612. Frozen transfer failures: how concentrated and recurrent are new errors?"""
from collections import defaultdict,Counter
from itertools import combinations
import os
import sys

import numpy as np

from common import REC, HERE, ARCHIVE, WORKING, digest, equivalent, timed, write
from panel import rows
from report import table
from partial_review import source
import relay_yeast as study


def products(before,after,owners):
    root,parts = {},defaultdict(list)
    for i,(a,b) in enumerate(zip(before,after,strict=True)):
        if root.setdefault(a,b)!=b:
            raise ValueError("Prior group split")
        parts[b].append(i)
    for genes in parts.values():
        size = Counter(before[x] for x in genes)
        if len(size)==1:
            continue
        known = [x for x in genes if x in owners]
        added = {(x,y) for x,y in combinations(known,2) if before[x]!=before[y]}
        truth = {p for p in added if owners[p[0]]==owners[p[1]]}
        fp = added-truth
        info = dict(units=len(size),members=len(genes),known=len(known),
                    origins=len({owners[x] for x in known}),tp=len(truth),fp=len(fp))
        yield info,truth,fp


def run(dest):
    dest.mkdir()
    clock,receipts = {},{}
    with timed(clock,"baseline"):
        folder = REC/"confirmation/R141-ygob-seq"
        names = (folder/"out"/WORKING/"high_sensitivity_checkpoint/gene_names.txt").read_text().splitlines()
        _,_,_,_,truth,universe = study.ye.pillars.ygob.preflight(ARCHIVE)
        if set(names)!=set(universe) or len(names)!=len(universe):
            raise ValueError("Gene set")
        ids = {k:i for i,k in enumerate(names)}
        known = {ids[gene]:tag for gene,tag in study.ye.pillars.membership(truth).items()}
    joins,summary,added = [],[],{}
    anchor = None
    for arm,path in (("R423","native.npz"),("R610","projection.npz")):
        with timed(clock,arm):
            base = REC/f"results/{arm}-ygob"
            job, = rows(HERE/(arm+"_jobs.tsv"))
            receipts[arm] = job["sha256"]
            source(base,receipts[arm])
            control,candidate = rows(base/"scores.tsv")
            with np.load(base/path) as m:
                if anchor is None:
                    anchor = m["control"]
                if not equivalent(anchor,m["control"]):
                    raise ValueError("Different R141 control")
                p = list(products(m["control"],m["groups"],known))
            added[arm] = tuple(set().union(*(v[i] for v in p)) for i in (1,2))
            tp,fp = added[arm]
            if (sum(v[0]["units"]-1 for v in p)!=int(control["groups"])-int(candidate["groups"])):
                raise ValueError("Changed source sizes")
            if len(tp)!=int(candidate["added_tp"]) or len(fp)!=int(candidate["added_fp"]):
                raise ValueError("Different YGOB counts")
            for order,(v,_,_) in enumerate(p):
                joins.append(dict(arm=arm,idx=order,**v))
            errors = sorted((v[0]["fp"] for v in p if v[0]["fp"]),reverse=True)
            summary.append(dict(arm=arm,components=len(p),joins=sum(v[0]["units"]-1 for v in p),
                   correct_only=sum(bool(t) and not f for v,t,f in p),mixed=sum(bool(t) and bool(f) for v,t,f in p),
                   wrong_only=sum(not t and bool(f) for v,t,f in p),unlabelled=sum(not t and not f for v,t,f in p),
                   tp=len(tp),fp=len(fp),error_components=len(errors),worst=sum(errors[:1]),worst5=sum(errors[:5])))
    for i,k in enumerate(("tp","fp")):
        both = len(added["R423"][i]&added["R610"][i])
        for v in summary:
            v["shared_"+k] = both
    table(dest/"components.tsv",joins)
    table(dest/"summary.tsv",summary)
    write(dest/"verified.json",dict(dataset="ygob",job=os.environ["SLURM_JOB_ID"],clock=clock,
          code=digest(__file__),parents=receipts,files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
