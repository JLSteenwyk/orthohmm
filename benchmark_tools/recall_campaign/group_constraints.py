"""R867: necessary conditions on disjoint groups, not production inference."""
from collections import Counter, defaultdict
from itertools import combinations
import os
import shutil
import sys

from common import HERE, REC, digest, frozen, task_cpus, write
from direct_qfo import eligible_errors
from raw_score import Study
from raw_sources import roots
from report import table
from standalone_check import stamp
from validation_register import records


TRANSACTIONS = tuple((1<<max(0,k),1<<max(0,-k)) for k in range(-6,7))


def connected(edges):
    neighbors = defaultdict(set)
    for x,y in edges:
        if x>=y:
            raise ValueError("Expected ordered IDs")
        neighbors[x].add(y)
        neighbors[y].add(x)
    group = {}
    for v in sorted(neighbors):
        if v in group:
            continue
        group[v] = v
        todo = [v]
        while todo:
            for u in neighbors[todo.pop()]:
                if u not in group:
                    group[u] = v
                    todo.append(u)
    return group


def forced(links, labels):
    group = connected(links)
    return {(x,y) for x,y in labels if x in group and group[x]==group.get(y)}


def cross(source, owners):
    return {(x,y) for x,y in source if owners[x]!=owners[y]}


def cases(panel):
    refs = {(r["endpoint"],r["unit"]):r for r in records("R828_labels")}
    sets = {"VGNC":{"VGNC":dict.fromkeys(panel.vg,True)},**panel.sets}
    for name,units in sets.items():
        for unit,ref in sorted(units.items()):
            row = refs.pop((name,unit))
            if (row["identities"]!=stamp(sorted((x,y,v) for (x,y),v in ref.items()))
                    or int(row["positive"])!=sum(ref.values())):
                raise ValueError("Changed positive or negative reference label")
            good = {p for p,s in ref.items() if s}
            true = cross(good,panel.sp)
            if name=="VGNC":
                # Errors outside a positive component cannot enter any witness.
                by_group = defaultdict(set)
                for i,g in connected(true).items():
                    by_group[g].add(i)
                inside = (p for members in by_group.values() for p in combinations(sorted(members),2))
                false = set(eligible_errors(inside,panel.labels,panel.sp))
            else:
                negative = {p for p,s in ref.items() if not s}
                if len(negative)!=int(row["negative"]):
                    raise ValueError("Negative count")
                false = cross(negative,panel.sp)
            yield name,unit,len(good),true,false
    if refs:
        raise ValueError("Missing reference unit")


def conflicts(true, bad):
    neighbors = defaultdict(set)
    for x,y in true:
        neighbors[x].add(y)
        neighbors[y].add(x)
    for x,y in sorted(bad):
        if (x,y) in true:
            yield (x,y),0,((x,y),)
        for v in sorted(neighbors[x] & neighbors[y]):
            yield (x,y),v,((min(x,v),max(x,v)),(min(y,v),max(y,v)))


def allocate(triples,positive_cost,negative_cost):
    # A label may be charged many times, but never above its capacity.
    used,errors = Counter(),Counter()
    for (x,y),v,edges in triples:
        room = negative_cost-errors[x,y]
        if room<1:
            continue
        count = min(room,positive_cost-max(used[e] for e in edges))
        if count:
            errors[x,y] += count
            for e in edges:
                used[e] += count
            yield x,y,v,count


def design(name,unit,n,true,false):
    labels = connected(true)
    bad = forced(true,false)
    parts = set(labels[x] for x,_ in bad)
    triples = list(conflicts(true,bad))
    use = Counter(edge for _,_,edges in triples for edge in edges)
    closing = Counter(q for q,_,_ in triples)
    # Charge scarce alternatives first. Break ties by protein index.
    triples.sort(key=lambda row:(len(row[2]),closing[row[0]]+sum(use[t] for t in row[2]),row[:2]))
    shared = dict(endpoint=name,unit=unit)
    info = dict(**shared, positive=n,cross=len(true),within=n-len(true),
                proteins=len(labels),components=len(set(labels.values())),
                forced_negative=len(bad),conflicted_components=len(parts),
                implicated=sum(labels[x] in parts for x,_ in true),
                overlap=len(true & bad),two_step=len(triples)-len(true & bad),
                negatives_with_witness=len(closing),positives_with_witness=len(use),
                pos_signature=stamp(sorted(true)),forced_signature=stamp(sorted(bad)))
    summaries,certificates = [],[]
    for a,b in TRANSACTIONS:
        packed = list(allocate(triples,a,b))
        count = sum(z for x,y,v,z in packed)
        summaries.append(dict(**shared,fn_cost=a,fp_cost=b,total=count,
                         witnesses=len(packed),certificate=stamp(packed)))
        certificates.extend(dict(**shared,fn_cost=a,fp_cost=b,x=x,y=y,v=v,weight=w)
                            for x,y,v,w in packed)
    return info,summaries,certificates


def run(label):
    if task_cpus()!=1 or shutil.disk_usage(REC).free<220*2**30:
        raise ValueError("Resources")
    out = REC/"results"/label
    out.mkdir()
    data = Study("qfo",frozen("qfo","seq")/"input",roots()["qfo"])
    units,profiles,proof = [],[],[]
    for args in cases(data.qfo):
        row,summary,certs = design(*args)
        units.append(row)
        profiles.extend(summary)
        proof.extend(certs)
        print(row["unit"],row["positive"],row["forced_negative"],len(certs),flush=True)
    if len(units)!=20 or len(profiles)!=260:
        raise ValueError("Incomplete constraints")
    table(out/"units.tsv",units)
    table(out/"profiles.tsv",profiles)
    if proof:
        table(out/"private.tsv",proof)
    if sum(p.stat().st_size for p in out.iterdir()) >= 2*2**30:
        raise ValueError("Exceeded witness allowance")
    write(out/"verified.json",dict(dataset="qfo",job=os.environ["SLURM_JOB_ID"],
          inputs=data.input_sha,reference=stamp(data.manifest),
          protocol=digest(HERE/"GROUP_CONSTRAINTS.md"),driver=digest(__file__),
          labels=digest(HERE/"R828_labels.tsv"),files={p.name:digest(p) for p in out.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1])
