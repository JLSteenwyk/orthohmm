"""R342-343. Reserve evidence for disjoint taxon spans before filling the marker budget."""
import os
from statistics import median
import sys

import numpy as np
import marker_topology as guide
import marker_reach as parent
from common import REC,digest,read,write,timed,task_cpus
from panel import rows
from partial_markers import mincut
from partial_review import source,topology
from report import table


def candidates(groups,sp,lengths):
    result = []
    for i,group in enumerate(groups):
        genes = np.asarray(group,dtype=np.int64)
        count = np.bincount(sp[genes])
        take = genes[count[sp[genes]]==1]
        if len(take)>=2:
            result.append((-len(take),-float(median(lengths[take])),i,take.tolist()))
    return [item[-1] for item in sorted(result)]


def cover(spans,n,budget=200):
    selected = set()
    connected = 0
    for _ in range(3):
        label = np.arange(n)
        for i,edge in enumerate(spans):
            if i in selected or len(selected)==budget:
                continue
            comps = np.unique(label[edge])
            if len(comps)<2:
                continue
            label[np.isin(label,comps)] = comps[0]
            selected.add(i)
            if np.all(label==label[0]):
                connected += 1
                break
    reserved = len(selected)
    for i in range(len(spans)):
        if len(selected)==budget:
            break
        selected.add(i)
    return sorted(selected),reserved,connected


def analyze(row,dest):
    root,status = parent.locate(row["stage"],row["case"])
    _,seqs,_,_,taxa,names,sp,groups,evidence = parent.load(root)
    if status["status"]!=row["status"] or row["status"]=="complete" or evidence!=row["source"]:
        raise ValueError("Exposed sample changed")
    n = len(taxa)
    sets = candidates(groups,sp,np.array([len(seqs[v]) for v in names]))
    registered = REC/"results/R288-exposed"/(row["case"]+".json")
    control = [[names[v] for v in block] for block in sets[:200]]
    if (digest(registered)!=row["marker_list"] or read(registered)!=control
            or len(sets)!=int(row["eligible"])):
        raise ValueError("R288 not reproduced")
    spans = [sp[genes] for genes in sets]
    before = mincut(n,spans[:200])
    if before!=int(row["minimum_cut"]) or before>=3:
        raise ValueError("Changed prior decision")
    all_cut = mincut(n,spans)
    take,reserved,connected = cover(spans,n)
    actual = mincut(n,[spans[i] for i in take])
    markers = [[names[g] for g in sets[i]] for i in take]
    if actual<connected or max(before,actual)>all_cut or len(take)!=min(200,len(sets)):
        raise ValueError("Invalid connectivity")
    output = dest/(row["case"]+".json")
    write(output,markers)
    return dict(stage=row["stage"],case=row["case"],condition=row["condition"],seed=row["seed"],
        taxa=n,available=len(sets),selected=len(markers),before=before,all_cut=all_cut,after=actual,
        reserved=reserved,connected=connected,displaced=sum(i>=200 for i in take),advance=actual>=3,
        markers=digest(output),source=evidence)


def run(dest):
    parent.validate()
    ref = REC/"results/R288-exposed"
    source(ref)
    selected = [r for r in rows(ref/"reach.tsv") if r["status"]!="complete" and r["admissible"]=="False"]
    if len(selected)!=23:
        raise ValueError("Unregistered exposure")
    dest.mkdir()
    clock,output = {},[]
    for r in selected:
        with timed(clock,r["case"]):
            output.append(analyze(r,dest))
    table(dest/"coverage.tsv",output)
    write(dest/"verified.json",dict(dataset="exposed",job=os.environ["SLURM_JOB_ID"],clock=clock,
        method=digest(__file__),parent=digest(ref/"verified.json"),
        files={p.name:digest(p) for p in dest.iterdir()}))


def evaluate(dest):
    parent.validate()
    ref = REC/"results/R342-exposed"
    if source(ref)["method"]!=digest(__file__) or not hasattr(guide,"estimate"):
        raise ValueError("Wrong marker scripts")
    dest.mkdir()
    clock,output = {},[]
    for r in rows(ref/"coverage.tsv"):
        if r["advance"]!="True":
            continue
        key = r["case"]
        with timed(clock,key):
            root,status = parent.locate(r["stage"],key)
            files,seqs,owners,families,taxa,names,sp,groups,evidence = parent.load(root)
            if status["status"]=="complete" or evidence!=r["source"]:
                raise ValueError("Unexpected marker data")
            work = dest/key
            work.mkdir()
            estimate = guide.estimate(files,seqs,owners,families,taxa,read(ref/(key+".json")),work,task_cpus())
            raw = guide.truth_path(r)
            target = guide.pruned(raw,taxa,work/"truth.nwk")
            result = topology(target,estimate)
            output.append(dict(case=key,stage=r["stage"],source=digest(raw),
                       **result,passed=result["split_recall"]>=.8))
    if not output:
        raise ValueError("No new estimates")
    table(dest/"trees.tsv",output)
    write(dest/"verified.json",dict(dataset="exposed",job=os.environ["SLURM_JOB_ID"],clock=clock,
        method=digest(__file__),parent=digest(ref/"verified.json"),files={"trees.tsv":digest(dest/"trees.tsv")}))


if __name__=="__main__":
    {"R342-exposed":run,"R343-exposed":evaluate}[sys.argv[1]](REC/"results"/sys.argv[1])
