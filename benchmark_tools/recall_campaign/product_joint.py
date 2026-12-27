"""R884. Matched agreement paths on QfO labels across all three runs."""
from collections import Counter
from itertools import islice
import os
from pathlib import Path
import shutil
import sys

from common import HERE,REC,digest,frozen,task_cpus,write
import direct_qfo as q
import numpy as np
import product_paths as p
from raw_rerun import tasks
from report import table
from validation_register import records


ARMS = ("control","recovery","external")


def masks(panel,arm,products):
    (a,b),hashes,path,pin = products
    record, = records("R882_inventory",arm=arm)
    if hashes!=[record["seq"],record["groups"]] or pin!=record["pairs"] or digest(path)!=pin:
        raise ValueError("Wrong input file")
    ours = arm!="external"
    with path.open() as stream:
        keys = np.fromiter(q.native(stream,ours,panel.genes if ours else panel.accessions,panel.sp),np.int64)
    selected = q.restrict(keys,panel.selected)
    errors = p.eligible(panel,a)|p.eligible(panel,b)|set(q.eligible_errors(selected,panel.labels,panel.sp))
    def code(edge):
        x,y = edge
        if panel.sp[x]==panel.sp[y]:
            return 0
        return int(a[x]==a[y])+2*(b[x]==b[y])+4*(edge in selected)
    subset = {k:code(k) for k in panel.vg}
    subset.update({k:code(k) for k in errors})
    for trees in panel.sets.values():
        for source in trees.values():
            subset.update({k:code(k) for k in source})
    return subset,errors


def combine(panel,arms,errors):
    if set(arms)!=set(ARMS):
        raise ValueError("Missing configuration")
    for endpoint,unit,n,true,false in p.cases(panel):
        if endpoint=="VGNC":
            yes,no = panel.vg,errors
        else:
            labels = panel.sets[endpoint][unit]
            yes = [edge for edge,v in labels.items() if v]
            no = false
        if len(yes)!=n:
            raise ValueError("Different positives")
        for kind,pairs in (("tp",yes),("fp",no)):
            counts = Counter()
            for x,y in pairs:
                path = tuple(arms[a].get((x,y),0) if endpoint=="VGNC" and kind=="fp"
                             else arms[a][x,y] for a in ARMS)
                cross = int(panel.sp[x]!=panel.sp[y])
                if not cross and any(path):
                    raise ValueError("Same-species prediction")
                if kind=="tp" or any(path):
                    counts[(cross,*path)] += 1
            for (cross,*values),count in sorted(counts.items()):
                yield dict(endpoint=endpoint,unit=unit,kind=kind,cross=cross,
                           **dict(zip(ARMS,values,strict=True)),count=count)


def run(label):
    if task_cpus()!=1 or shutil.disk_usage(REC).free<220*2**30:
        raise ValueError("Resources")
    dest = REC/"results"/label
    dest.mkdir()
    study = p.Study("qfo",frozen("qfo","seq")/"input",p.roots()["qfo"])
    paths = {(key.rsplit("-",1)[1].lower(),arm):Path(path) for key,arm,path in islice(tasks("qfo"),4)}
    arms,errors = {},set()
    for arm in ARMS:
        products = p.comparator(study.qfo) if arm=="external" else p.own(study.qfo,arm,paths)
        arms[arm],misses = masks(study.qfo,arm,products)
        errors.update(misses)
        print(arm,len(arms[arm]),len(misses),flush=True)
        del products
    rows = list(combine(study.qfo,arms,errors))
    positive = [r for r in rows if r["kind"]=="tp"]
    negative = [r for r in rows if r["kind"]=="fp"]
    for r in records("R882_paths"):
        for col,data in (("tp",positive),("fp",negative)):
            seen = sum(x["count"] for x in data if x["endpoint"]==r["endpoint"]
                       and x["unit"]==r["unit"] and x[r["arm"]]==int(r["mask"]))
            if seen!=int(r[col]):
                raise ValueError("Different joint counts")
    table(dest/"positive.tsv",positive)
    table(dest/"negative.tsv",negative)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset="qfo",
          source=digest(__file__),protocol=digest(HERE/"PRODUCT_PATHS.md"),reader=digest(p.__file__),
          inputs=study.input_sha,refs=p.cli.stamp(study.manifest),
          files={k:digest(dest/k) for k in ("positive.tsv","negative.tsv")}))


if __name__=="__main__":
    run(sys.argv[1])
