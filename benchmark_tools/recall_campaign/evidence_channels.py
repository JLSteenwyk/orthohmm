"""R699-700: post-selection support of native calls on paired predictions."""
from collections import Counter
from itertools import product
import os
import sys

import numpy as np

import sim_compare_audit as compare
from common import HERE, REC, PHY, WORKING, frozen, read, write, digest, task_cpus, timed
from endpoint_tables import keyed
from evaluate_replay import gene_species, pair_rows
from panel import rows
from reference import Dataset, contains, packed
from report import table
from standalone_check import reference
from timed_results import fingerprint


TIERS = ("none","native_high","native_medium","hmm_complement","hmm_island")
CHANNEL = {tag:i for i,tag in enumerate(TIERS)}
RAW = "orthohmm_pairwise_orthologs.tsv"
CONF = "orthohmm_pairwise_orthologs_confidence.tsv"
JOINS = "orthohmm_recovery.tsv"


def joined(records, owners, summary):
    genes, labels, parts = {}, {}, set()
    for r in records:
        parent, part, tag = (r[k] for k in ("recovery_family","source_family","evidence"))
        if tag not in TIERS[3:] or labels.setdefault(parent,tag)!=tag or (parent,part) in parts:
            raise ValueError("Ambiguous evidence")
        parts.add((parent,part))
        for gene in r["genes"].split(","):
            if gene in genes or gene not in owners:
                raise ValueError("Invalid member")
            genes[gene] = (parent, part, CHANNEL[tag])
    if (summary["cross_family_confidence"]!="medium" or len(parts)!=summary["source_families"]
            or Counter(labels.values())!=summary["evidence"] or len(labels)!=summary["families"]):
        raise ValueError("Incomplete recovery table")
    return genes


def channel(a, b, level, source):
    left, right = source.get(a), source.get(b)
    if left and right and left[0]==right[0] and left[1]!=right[1]:
        if level!="medium" or left[2]!=right[2]:
            raise ValueError("Invalid cross-source confidence")
        return left[2]
    return CHANNEL["native_"+level]


def catalog(root, ids, owners, treatment):
    folder = root/"out"/PHY
    summary = read(folder/"provenance_manifest.json").get("family_recovery")
    if (summary is not None)!=treatment or (folder/JOINS).exists()!=treatment:
        raise ValueError("Wrong arm")
    source = joined(rows(folder/JOINS), owners, summary) if treatment else {}
    total = read(folder/"reconciliation_summary.json")["ortholog_pairs"]
    vectors = np.empty(total, dtype=np.int64)
    categories = np.empty(total, dtype=np.uint8)
    n = len(ids)
    for i, ((a,b),level) in enumerate(pair_rows(folder,owners)):
        u,v = ids[a],ids[b]
        vectors[i] = (u*n+v) if u<v else (v*n+u)
        categories[i] = channel(a,b,level,source)
    cross = np.count_nonzero(categories>=3)
    if cross!=(summary["cross_family_pairs"] if treatment else 0):
        raise ValueError("Missing cross-source predictions")
    perm = vectors.argsort()
    vectors = vectors[perm]
    if (vectors[1:]<=vectors[:-1]).any():
        raise ValueError("Duplicate native pair")
    proof = dict(calls=digest(folder/RAW),confidence=digest(folder/CONF),
                 joins=digest(folder/JOINS) if treatment else "NA",search=fingerprint(root),
                 predictions=total,cross=int(cross))
    return vectors,categories[perm],proof


def directions(pairs, q, t, n):
    if len(q)!=len(t) or min(q.min(),t.min())<0 or max(q.max(),t.max())>=n:
        raise ValueError("Invalid query/target pairs")
    directed = q.astype(np.int64)*n + t
    directed.sort()
    return (contains(directed,pairs).astype(np.int8) +
            contains(directed,pairs%n*n+pairs//n))


def pair_table(left, right, base, n):
    if left[2]["search"]!=right[2]["search"]:
        raise ValueError("Changed primary search")
    all_keys = np.union1d(left[0],right[0])
    labels = []
    for keys, types, _ in (left,right):
        v = np.zeros(len(all_keys),dtype=np.uint8)
        v[np.searchsorted(all_keys,keys)] = types
        labels.append(v)
    if np.any((labels[1]>=3) & (labels[0]>0)):
        raise ValueError("Cross-source prediction previously present")
    folder = base/"out"/WORKING/"high_sensitivity_checkpoint"
    direction = directions(all_keys, np.load(folder/"hit_queries.npy",mmap_mode="r"),
                           np.load(folder/"hit_targets.npy",mmap_mode="r"),n)
    return all_keys,(labels[0]*5+labels[1])*3+direction


def annotate(info, bins, positive, negative):
    if (positive & negative).any():
        raise ValueError("Inconsistent labels")
    numbers = [np.bincount(k,minlength=45) for k in (bins,bins[positive],bins[negative])]
    if any(len(a)!=45 for a in numbers):
        raise ValueError("Unexpected evidence channels")
    for i,j,d in product(range(3),range(5),range(3)):
        k = (i*5+j)*3+d
        total,tp,fp = (int(values[k]) for values in numbers)
        if not total:
            continue
        if not (i or j):
            raise ValueError("Neither arm reports pair")
        yield dict(**info,before=TIERS[i],after=TIERS[j],directions=d,
                   predicted=total,tp=tp,fp=fp,unlabelled=total-tp-fp)


def archive(info, doc, records):
    phase, condition, seed = info["phase"],info["condition"],int(info["seed"])
    ready,_ = compare.plan.materialize(info,doc)
    name,truth,_,owners,_ = ready
    item = dict(phase=phase,condition=condition,seed=seed,mode="phy",truth=info["truth"])
    called = list(compare.reference(records,ready,item))
    bases = [records[tag,condition,seed]["base"]/name/"phy" for tag in compare.OH[phase]]
    ids = {g:i for i,g in enumerate((bases[0]/"out"/WORKING/"high_sensitivity_checkpoint"/
                                     "gene_names.txt").read_text().splitlines())}
    if ids.keys()!=owners.keys():
        raise ValueError("Missing genes")
    def encode(calls):
        return np.array(sorted(min(ids[a],ids[b])*len(ids)+max(ids[a],ids[b])
                               for a,b in calls),dtype=np.int64)
    arms = [catalog(root,ids,owners,i==1) for i,root in enumerate(bases)]
    for pairs,(keys,_,_) in zip(called,arms,strict=True):
        if not np.array_equal(encode(pairs),keys):
            raise ValueError("Native simulation calls differ")
    keys,code = pair_table(*arms,bases[0],len(ids))
    correct = contains(encode(compare.native.pair_set(truth["ortholog_pairs"])),keys)
    tag = dict(condition=condition,seed=seed)
    return (list(annotate(tag,code,correct,~correct)),
            [dict(**tag,arm=k,**data[2]) for k,data in zip(("control","recovery"),arms,strict=True)])


def simulation(phase):
    source = compare.stored()
    hist, proof = [], []
    for info, doc in zip(*compare.plan.inputs(),strict=True):
        if info["phase"]!=phase:
            continue
        data,stamps = archive(info,doc,source)
        hist.extend(data)
        proof.extend(stamps)
    if len(proof)!={"final":140,"additional_large":20}[phase]:
        raise ValueError("Incomplete phase")
    return hist,proof


def qfo():
    d = Dataset("qfo")
    bases = [frozen("qfo"), REC/"production/R139-qfo-phy"]
    owners = gene_species(bases[1]/"input",read(bases[1]/"manifest.json")["inputs"])
    if d.ids.keys()!=owners.keys():
        raise ValueError("Different inputs")
    arms,proof,events = [],[],[]
    for arm,base in zip(("control","recovery"),bases,strict=True):
        _,expect = reference("qfo","phy",arm)
        obs = catalog(base,d.ids,owners,arm=="recovery")
        item = obs[2]
        if item["search"]!=expect["search"] or item["calls"]!=expect["pairs"] or item["joins"]!=expect["evidence"]:
            raise ValueError("Different QfO calls or provenance")
        proof.append(dict(arm=arm,**item))
        arms.append(obs)
    pairs,bins = pair_table(*arms,bases[0],d.n)
    scores = keyed(rows(HERE/"R492_audit.tsv"),"mode","arm","endpoint")
    for ref in d.refs:
        keep = ref.eligible
        if len(np.unique(ref.keys[keep]))!=keep.sum():
            raise ValueError(("Reference counts repeated labels",ref.name))
        positive = contains(np.sort(ref.keys[keep & ref.positive]),pairs)
        if ref.macro:
            negative = contains(np.sort(ref.keys[keep & ~ref.positive]),pairs)
        else:
            fp = ref.false_positives(ref.prediction(pairs=pairs),pairs=pairs)
            a,b = np.array(sorted(fp),dtype=np.int64).reshape((-1,2)).T
            negative = contains(np.sort(packed(a,b,d.n)),pairs)
        cells = list(annotate(dict(endpoint=ref.name),bins,positive,negative))
        for arm,direction in (("control","before"),("recovery","after")):
            score = scores["phy",arm,ref.name]
            for metric in ("tp","fp"):
                if sum(r[metric] for r in cells if r[direction]!="none")!=int(score[metric]):
                    raise ValueError("Raw count differs")
        events.extend(cells)
    return events,proof


def run(name):
    phase = name.split("-")[1]
    if task_cpus()!=1:
        raise ValueError("One evaluator")
    dest = REC/"results"/name
    dest.mkdir()
    timing = {}
    with timed(timing, phase):
        events,proof = qfo() if phase=="qfo" else simulation(phase)
    table(dest/"bins.tsv",events)
    table(dest/"proof.tsv",proof)
    write(dest/"verified.json",dict(dataset=phase,job=os.environ["SLURM_JOB_ID"],timing=timing,
          script=digest(__file__),reader=digest(HERE.parent/"speed_campaign/evaluate_replay.py"),
          files={k:digest(dest/k) for k in ("bins.tsv","proof.tsv")}))


if __name__=="__main__":
    run(sys.argv[1])
