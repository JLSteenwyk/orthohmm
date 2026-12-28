"""R1027. Trace yeast errors as whole, unordered co-membership pairs."""
from collections import Counter
from itertools import combinations, combinations_with_replacement
import os
import shutil
import sys

from common import REC, digest, read, task_cpus, timed, write
from report import table
from validation_register import records
import yeast_masks as source
import yeast_verify as verify


CATEGORIES = ("positive_many","positive_one","negative_many","negative_one")
SCOPES = ("full","drop_pillar")


def direction(groups, peer, truth, kinds):
    retained, unique = Counter(), Counter()
    for family in groups.values():
        for a,b in combinations([g for g in family if g in truth], 2):
            x,y = truth[a],truth[b]
            i,j = kinds[x],kinds[y]
            if j < i:
                i,j = j,i
            counts = retained if peer[a] == peer[b] else unique
            counts[i,j,"tp" if x == y else "fp"] += 1
    return retained,unique


def classify(prior, after, labels, screen):
    a,b = map(source.membership,(prior,after))
    truth = source.membership(labels)
    if a.keys() != b.keys() or not truth.keys() <= a.keys():
        raise ValueError("Gene universe changed")
    # An index pair always refers to unordered endpoint types, not query and target.
    kinds = {k:2*int(k not in screen)+int(len(genes)==1) for k,genes in labels.items()}
    common,removed = direction(prior,b,truth,kinds)
    again,added = direction(after,a,truth,kinds)
    if common != again:
        raise ValueError("Intersection differs between the two directions")
    for i,j in combinations_with_replacement(range(4),2):
        yield dict(first=CATEGORIES[i],second=CATEGORIES[j],
                   retained_tp=common[i,j,"tp"],retained_fp=common[i,j,"fp"],
                   added_tp=added[i,j,"tp"],added_fp=added[i,j,"fp"],
                   lost_tp=removed[i,j,"tp"],removed_fp=removed[i,j,"fp"])


def rows(groups,pillars,exact,positive):
    if not positive <= pillars.keys():
        raise ValueError("Unrecognized pillar")
    result = []
    for scope in SCOPES:
        scored = dict(source.labels(pillars,exact,scope))
        for mode in source.MODES:
            data = list(classify(groups[mode,"control"],groups[mode,"recovery"],scored,positive))
            prior, = records("R1015_changes",scope=scope,mode=mode)
            for field in data[0]:
                if field.endswith(("_tp","_fp")) and sum(r[field] for r in data)!=float(prior[field]):
                    raise ValueError(("Original totals",scope,mode,field))
            result.extend(dict(scope=scope,mode=mode,**r) for r in data)
    return result


def run(name):
    if name!="R1027-ygob" or task_cpus()!=1 or shutil.disk_usage(REC).free<200*2**30:
        raise ValueError("Resources")
    dest = REC/"results"/name
    dest.mkdir()
    clock = {}
    with timed(clock,"inputs"):
        first = verify.checked("R1014-ygob",verify.__file__)
        second = verify.checked("R1015-ygob",source.__file__)
        if read(second/"verified.json")["prior"] != digest(first/"verified.json"):
            raise ValueError("Screen receipt mismatch")
        sets = read(first/"sets.json")
        _,seqs,_,pillars,_ = verify.load_yeast(read(verify.src.OLD))
        data = source.predictions(set(seqs),pillars)
    with timed(clock,"counts"):
        counts = rows(data,pillars,set(sets["exact"]),set(sets["positive"]))
        table(dest/"pairs.tsv",counts)
    write(dest/"verified.json",dict(dataset="ygob",job=os.environ["SLURM_JOB_ID"],script=digest(__file__),
          prior=digest(second/"verified.json"),clock=clock,files={"pairs.tsv":digest(dest/"pairs.tsv")}))


if __name__=="__main__":
    run(sys.argv[1])
