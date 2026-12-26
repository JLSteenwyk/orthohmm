"""R346. Reconstruct each marker from independent source IDs, then infer and audit guides."""
from itertools import product
import os
import shutil
import sys

import numpy as np
import marker_profiles as search
from common import REC,read,write,digest,timed,task_cpus
from partial_review import source,topology
from panel import rows
from report import table

span = search.parent
guide = span.guide


def validate_sets(markers,names,sp,groups):
    seen = set()
    fragments = []
    for r in markers:
        ids = r["origin"]
        if len(ids) not in (1,2) or len(set(ids))!=len(ids) or seen.intersection(ids):
            raise ValueError("Reused marker")
        seen.update(ids)
        parts = []
        for i in ids:
            count = np.bincount(sp[groups[i]])
            genes = [int(k) for k in groups[i] if count[sp[k]]==1]
            if not genes:
                raise ValueError("Empty source")
            parts.append(genes)
        flat = sum(parts,[])
        if len(flat)<2 or len(set(sp[flat]))!=len(flat) or [names[k] for k in flat]!=r["genes"]:
            raise ValueError("Unexpected marker contents")
        fragments.append(parts)
    spans = [sp[sum(parts,[])] for parts in fragments]
    return fragments,span.mincut(len(np.unique(sp)),spans)


def purity(original,names,parts):
    f = original.parents[3]/"prepared"/original.parents[1].name/"truth.json"
    truth = read(f)
    pairs = {tuple(sorted(item)) for item in truth["ortholog_pairs"]}
    if len(pairs)!=truth["ortholog_pair_count"] or not set(names)<={g for group in truth["families"].values() for g in group}:
        raise ValueError("Different truth")
    tp = fp = mixed = joins = 0
    for part in parts:
        if len(part)!=2:
            continue
        joins += 1
        labels = [tuple(sorted((names[a],names[b]))) in pairs for a,b in product(*part)]
        tp += sum(labels)
        fp += len(labels)-sum(labels)
        mixed += int(not all(labels))
    return dict(bridged=joins,impure=mixed,cross_tp=tp,cross_fp=fp,reference=digest(f))


def one(row,ref,dest,clock,cpu):
    key = row["case"]
    root,status = span.parent.locate(row["stage"],key)
    files,seqs,species,_,taxa,names,sp,groups,sha = span.parent.load(root)
    if status["status"]=="complete" or sha!=row["source"]:
        raise ValueError("Unexpected panel")
    markers = read(ref/(key+".json"))
    parts,cut = validate_sets(markers,names,sp,groups)
    if cut!=int(row["cuts"]) or len(markers)!=int(row["selected"]) or (cut>=3)!=(row["advance"]=="True"):
        raise ValueError("Changed acceptance")
    eligible = cut>=3
    metrics = {}
    if eligible:
        with timed(clock,key+"_infer"):
            path = dest/key
            path.mkdir()
            block = [r["genes"] for r in markers]
            # All sources are rechecked above. Give these composite markers separate IDs.
            listing = [(f"Guide{i:07d}",tuple(v)) for i,v in enumerate(block)]
            estimated = guide.estimate(files,seqs,species,listing,taxa,block,path,cpu)
    with timed(clock,key+"_verify"):
        raw = guide.truth_path(row)
        check = purity(raw,names,parts)
        if check["bridged"]!=int(row["used"]):
            raise ValueError("Inconsistent bridge count")
        if eligible:
            truth = guide.pruned(raw,taxa,path/"truth.nwk")
            metrics = topology(truth,estimated)
    return dict(stage=row["stage"],case=key,accepted=eligible,cut=cut,**check),metrics


def run(dest):
    span.parent.validate()
    ref = REC/"results/R345-exposed"
    if source(ref)["method"]!=digest(search.__file__) or not hasattr(guide,"estimate"):
        raise ValueError("Changed method")
    dest.mkdir()
    clock,observations,trees = {},[],[]
    for row in rows(ref/"coverage.tsv"):
        status,metrics = one(row,ref,dest,clock,task_cpus())
        observations.append(status)
        if metrics:
            trees.append(dict(**status,**metrics))
    if len(observations)!=23 or len(trees)!=sum(r["accepted"] for r in observations):
        raise ValueError("Incomplete evaluation")
    table(dest/"bridges.tsv",observations)
    if trees:
        table(dest/"trees.tsv",trees)
    write(dest/"verified.json",dict(dataset="exposed",job=os.environ["SLURM_JOB_ID"],clock=clock,
          code=digest(__file__),parent=digest(ref/"verified.json"),trees=len(trees),
          tools={k:digest(shutil.which(k)) for k in ("mafft","FastTree")},
          files={p.name:digest(p) for p in dest.glob("*.tsv")}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
