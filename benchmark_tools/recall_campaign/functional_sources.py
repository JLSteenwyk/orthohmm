"""R773. Decompose submitted and scored QfO calls by their actual Phy provenance."""
from hashlib import sha256
from itertools import combinations
import os
import sys

import numpy as np

import expansion_outcomes as exp
import evidence_channels as ec
import functional_contrast as fn
from common import REC,WORKING,digest,frozen,read,task_cpus,timed,verify,write
from expansion_receipt import ORIGINAL,unpack
from report import table
from validation_register import records


ARMS = ("original","expanded","recovery")
ROOT = ("none","within","outside")


def labels(code):
    left,direction = divmod(int(code),3)
    left,recovery = divmod(left,5)
    original,expanded = divmod(left,3)
    if not (original or expanded or recovery) or (expanded and recovery>=3):
        raise ValueError("Invalid or overlapping prediction tier")
    return dict(original=ROOT[original],expanded=ec.TIERS[expanded],recovery=ec.TIERS[recovery],
                directions=direction)


def encode(keys,arms,direction):
    code = np.zeros(len(keys),np.int16)
    for width,(members,levels) in zip((3,3,5),arms,strict=True):
        if (not np.all(np.diff(members)>0) or len(levels)!=len(members) or
                not np.all((levels>0)&(levels<width))):
            raise ValueError("Unordered keys or unknown provenance")
        pos = np.searchsorted(keys,members)
        if not np.array_equal(keys[pos],members):
            raise ValueError("Missing prediction")
        code *= width
        code[pos] += levels
    if not np.all((direction>=0)&(direction<=2)):
        raise ValueError("Invalid number of directions")
    code = 3*code+direction
    counts = np.bincount(code)
    totals = [dict(**labels(k),submitted=int(counts[k])) for k in np.flatnonzero(counts)]
    return code,totals


def summarize(metric,keys,code,scores):
    """Store only occupied bins and arm-level sums. No unobserved score is imputed."""
    assignments = np.zeros(len(keys),np.int8)
    lookups = []
    for i,(ids,values) in enumerate(scores):
        pos = np.searchsorted(keys,ids)
        if (len(ids)!=len(values) or len(np.unique(pos))!=len(pos) or
                not np.array_equal(keys[pos],ids) or not np.isfinite(values).all()):
            raise ValueError("Invalid raw score population")
        assignments[pos] |= 1<<i
        lookups.append(pos)
    discrepancies = []
    for i,j in combinations(range(3),2):
        _,a,b = np.intersect1d(lookups[i],lookups[j],assume_unique=True,return_indices=True)
        changed = np.count_nonzero(scores[i][1][a]!=scores[j][1][b])
        discrepancies.append(dict(metric=metric,before=ARMS[i],after=ARMS[j],both=len(a),
                                  changed=int(changed)))
    census = []
    for i,pos in enumerate(lookups):
        bucket = code[pos]*8+assignments[pos]
        count = np.bincount(bucket)
        sums = np.bincount(bucket,weights=scores[i][1])
        for key in np.flatnonzero(count):
            k,mask = divmod(int(key),8)
            provenance = labels(k)
            if any(provenance[arm]=="none" and mask & (1<<j) for j,arm in enumerate(ARMS)):
                raise ValueError("Score for unsubmitted pair")
            census.append(dict(metric=metric,arm=ARMS[i],**provenance,mask=mask,
                               n=int(count[key]),total=float(sums[key])))
    return census,discrepancies


def original(d):
    root = REC/"official"/ORIGINAL
    stage,_,_ = unpack(ORIGINAL,"original")
    groups,pairs,receipt = exp.read_phy(d,"R660","original",exp.phy.__file__)
    source, = records("R747b_pairs")
    proof, = records("R666b_jobs")
    stamp = digest(root/"verified.json")
    if (stamp!=proof["sha256"] or receipt!=stage["freeze"] or
            fn.key_sha(pairs)!=source["packed"] or source["packed"]!=stage["pair_sha"] or
            source["names"]!=stage["checkpoint"]):
        raise ValueError("Different original-family source")
    data = read(root/"native.json")["evidence"]["functional"]
    record = dict(submitted=len(pairs),pair_sha=stage["pair_sha"],genes_sha=stage["checkpoint"],
                  assessment=stamp)
    a,b = np.divmod(pairs,d.n)
    return (pairs,1+(groups[a]!=groups[b]).astype(np.int8)),(record,root,data)


def inputs():
    source = [fn.prepare("phy",arm) for arm in ("control","candidate")]
    d = exp.dataset("qfo")
    names = list(map(fn.official._strip_to_uniprot,d.names))
    ids = {k:i for i,k in enumerate(names)}
    if len(ids)!=d.n or any(entry[1]!=names for entry in source):
        raise ValueError("Inconsistent accession order")
    first,raw = original(d)
    arms = [first]
    records_ = [raw]
    base = REC/"production/R139-qfo-phy"
    owners = ec.gene_species(base/"input",read(base/"manifest.json")["inputs"])
    if d.ids.keys()!=owners.keys():
        raise ValueError("Wrong gene universe")
    for (info,_,calls,folder,data,_),tag,run in zip(source,ARMS[1:],(frozen("qfo"),base),strict=True):
        keys,levels,proof = ec.catalog(run,d.ids,owners,tag=="recovery")
        prior, = records("R700_proof",arm="control" if tag=="expanded" else "recovery")
        if not np.array_equal(keys,calls) or any(prior[k]!=str(v) for k,v in proof.items()):
            raise ValueError("Unexpected control or recovery")
        arms.append((keys,levels))
        records_.append((info,folder,data))
    union = np.unique(np.concatenate([r[0] for r in arms]))
    path = frozen("qfo")/"out"/WORKING/"high_sensitivity_checkpoint"
    known = [np.load(path/f"hit_{k}.npy",mmap_mode="r",allow_pickle=False) for k in ("queries","targets")]
    code,totals = encode(union,arms,ec.directions(union,*known,d.n))
    return ids,records_,union,code,totals


def run(label):
    verify()
    if task_cpus()!=1:
        raise ValueError("One evaluator")
    dest = REC/"results"/label
    dest.mkdir()
    timing = {}
    with timed(timing,"bind"):
        ids,raw,keys,code,totals = inputs()
        table(dest/"union.tsv",totals)
    summary,samples,checks = [],[],[]
    for metric in fn.METRICS:
        with timed(timing,metric):
            scores = []
            for arm,(record,folder,studies) in zip(ARMS,raw,strict=True):
                data = studies[metric]
                pairs,values = fn.raw_scores(folder,metric,data,ids)
                scores.append((pairs,values))
                summary.append(dict(arm=arm,metric=metric,score=data["score"],n=len(values),
                            raw_sha256=data["raw_sha256"],mean=float(values.mean()),
                            **{k:record[k] for k in ("genes_sha","pair_sha","assessment","submitted")}))
            rows,overlap = summarize(metric,keys,code,scores)
            samples.extend(rows)
            checks.extend(overlap)
    table(dest/"scores.tsv",summary)
    table(dest/"cells.tsv",samples)
    table(dest/"common.tsv",checks)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset="qfo",clock=timing,
          script=digest(__file__),union=sha256(keys).hexdigest(),code=sha256(code).hexdigest(),
          sources={p.__name__:digest(p.__file__) for p in (exp,fn,ec)},
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1])
