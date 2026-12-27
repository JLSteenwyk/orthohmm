"""R786. Isolate ordinary and broad refinement on the same evidence. No new Phy calls."""
import csv
from hashlib import sha256
from itertools import combinations
import os
from pathlib import Path
import shutil
import sys

import numpy as np
from orthohmm import orthohmm as app
from orthohmm.accuracy import load_accuracy_checkpoint
from orthohmm.helpers import IndexedEdges

from common import HERE,REC,WORKING,digest,labels,read,read_groups,task_cpus,timed,verify,write
import dense_pairs as data
from dense_readback import verify as block_check
from report import table
from validation_register import records


BASE = REC/"results"
CLUSTERS = "orthohmm_edges_clustered.txt"
SUPER = "phylogeny_candidate_superfamilies.txt"
SIDE = [SUPER,"phylogeny_candidate_seeds.tsv","phylogeny_candidate_merges.json"]
BIN = 50
POLICIES = ("ordinary","broad","no_large")


def source(tag,seed,n,receipt):
    case = f"dense{n}_{seed}"
    base = BASE/("R704-"+tag)/case
    proof = receipt["proofs"][case]
    graph = proof["control_seq"]["hits"]
    inventory = {}
    for variant in ("control_seq","control_phy","recovery_seq","recovery_phy"):
        folder = base/variant
        saved = proof[variant]
        work = folder/"out"/WORKING
        chk = work/"high_sensitivity_checkpoint"
        data = read(folder/"metrics.json")
        audit = read(folder/"audit.json")
        cfg = data["metadata"]
        if (digest(folder/"audit.json")!=saved["audit"] or audit["metrics"]!=digest(folder/"metrics.json")
                or saved["status"]!="complete" or data["status"]!="complete" or
                saved["hits"]!=graph or any(digest(chk/k)!=v for k,v in graph.items())
                or cfg["search_result_order"]!="canonical" or cfg["leiden_seed"]!=4
                or cfg["cpm_resolution"]!=.1 or cfg.get("refinement_profile","default")!="default"):
            raise ValueError(("Different primary inputs",case,variant))
        for k in ["orthohmm_edges.txt",*(SIDE if variant.endswith("phy") else [])]:
            value = digest(work/k)
            if inventory.setdefault(k,value)!=value:
                raise ValueError(("Different graph or candidate sources",case,k))
    path = base/"control_seq"/"out"/WORKING
    inventory[CLUSTERS] = digest(path/CLUSTERS)
    return path,inventory


def restore(path):
    names,sp,*hits = load_accuracy_checkpoint(path/"high_sensitivity_checkpoint")
    ids = {x:j for j,x in enumerate(names)}
    a,b,s = [],[],[]
    with (path/"orthohmm_edges.txt").open() as f:
        for left,right,weight in csv.reader(f,delimiter="\t"):
            a.append(ids[left])
            b.append(ids[right])
            s.append(float(weight))
    edges = IndexedEdges(names,np.asarray(a,np.int32),np.asarray(b,np.int32),np.asarray(s,float))
    return ids,sp,hits,edges


def settings(method,n):
    if method=="observed":
        return n>=BIN,{}
    if method=="ordinary":
        return False,dict(copy_split_min_dataset_species=max(data.panel.SIZES)+1)
    if method not in ("broad","no_large"):
        raise ValueError(method)
    extra = {"copy_split_min_size":0} if method=="no_large" else {}
    return True,dict(copy_split_min_dataset_species=min(data.panel.SIZES),**extra)


def evaluate(root,method,n,initial,ids,sp,hits,edges):
    where = root/method
    work = where/WORKING
    work.mkdir(parents=True)
    names = edges.gene_names
    graph_only,options = settings(method,n)
    trace = []
    if method!="observed":
        options["copy_split_trace"] = trace
    raw = ([],[],[]) if graph_only else hits
    groups = app.refine_cluster_indices([list(part) for part in initial],*raw,edges.sources,
                                       edges.targets,sp,rbnh_scores=edges.weights,**options)
    result = labels(groups,len(names))
    with (work/CLUSTERS).open("x") as f:
        for part in groups:
            f.write(" ".join(sorted(names[j] for j in part))+"\n")
    (work/CLUSTERS).rename(where/"refined.txt")
    previous = digest(where/"refined.txt")
    shutil.copyfile(where/"refined.txt",work/CLUSTERS)
    app._expand_phylogeny_candidates(str(where),names,sp,hits,profile="satellite_v2")
    expanded = labels(read_groups(work/SUPER,ids),len(names))
    output = {path:digest(work/path) for path in SIDE}
    tallies = {}
    for size in ("large","medium"):
        entries = [c for c in trace if c[size+"_copy_eligible"]]
        tallies[size] = len(entries)
        tallies[size+"_genes"] = sum(c["size"] for c in entries)
    return {CLUSTERS:previous,**output},dict(refined=result,candidates=expanded),tallies


def bounds(reference):
    owners,positive,families = reference
    anchor = {name:i for i,name in enumerate(sorted(owners))}
    n = len(anchor)
    locus = {g:j for j,genes in enumerate(families) for g in genes}
    if set(locus)!=set(owners) or sum(len(g) for g in families)!=n:
        raise ValueError("Wrong founder assignment")
    targets = np.fromiter((anchor[a]*n+anchor[b] for a,b in positive),np.int64)
    targets.sort()
    _,species = np.unique([owners[name] for name in anchor],return_inverse=True)
    founders = np.array([locus[name] for name in anchor])
    return anchor,species,founders,targets


def shared(assignment,reference):
    species,founders,targets = reference
    n = len(species)
    if len(assignment)!=n or min(assignment)<0:
        raise ValueError("Different shared genes")
    _,y = np.unique(assignment,return_inverse=True)
    y = y.ravel()
    species = species.ravel()
    order = np.argsort(y,kind="stable")
    ends = np.cumsum(np.bincount(y))
    chunks = []
    for block in np.split(order,ends[:-1]):
        a,b = np.triu_indices(len(block),1)
        keep = species[block[a]]!=species[block[b]]
        chunks.append(block[a[keep]]*n+block[b[keep]])
    pairs = np.sort(np.concatenate(chunks))
    hits = np.isin(pairs,targets,assume_unique=True,kind="sort")
    intersections = np.unique(np.column_stack([y,founders]),axis=0)
    fragmented = int((np.bincount(intersections[:,1])>1).sum())
    merged = int((np.bincount(intersections[:,0])>1).sum())
    tp = int(hits.sum())
    metrics = dict(positive=len(targets),present=tp,other=len(pairs)-tp,
                   retained=tp/len(targets),fraction=tp/len(pairs) if len(pairs) else None,
                   groups=len(ends),singletons=int((np.bincount(y)==1).sum()),
                   fragmented=fragmented,merged=merged,pairs_sha=sha256(pairs).hexdigest())
    return metrics,dict(positive=pairs[hits],other=pairs[~hits])


def compare(a,b):
    values = {}
    for k in ("positive","other"):
        overlap = len(np.intersect1d(a[k],b[k],assume_unique=True))
        values[k+"_new"] = len(b[k])-overlap
        values[k+"_lost"] = len(a[k])-overlap
    return values


def scenario(dest,i,n,saved,basis):
    seed = data.panel.SEEDS[i]
    path,inventory = source(f"p{i}",seed,n,saved)
    root = dest/f"dense{n}_{seed}"
    work = root/WORKING
    work.mkdir(parents=True)
    ids,sp,hits,edges = restore(path)
    if len(np.unique(sp))!=n:
        raise ValueError("Wrong size")
    anchor,*expected = basis
    sub = np.array([ids[name] for name in anchor])
    panel,fp = np.unique(sp[sub],return_inverse=True)
    if len(panel)!=48 or len(set(zip(fp,expected[0])))!=48:
        raise ValueError("Unmatched shared species")
    app.execute_leiden(.1,str(root),edges=edges,include_isolates=True,seed=4)
    initial = app.read_index_clusters(work/CLUSTERS,edges.gene_names)
    default = "broad" if n>=BIN else "ordinary"
    original,_,_ = evaluate(root,"observed",n,initial,ids,sp,hits,edges)
    if any(value!=inventory[name] for name,value in original.items()):
        raise ValueError(("Unmodified replay failed",seed,n,original,inventory))
    evidence = dict(seed=seed,taxa=n,default=default,graph=inventory["orthohmm_edges.txt"],
                    pre=digest(work/CLUSTERS),refined=original[CLUSTERS],candidate=original[SUPER],
                    merges=original[SIDE[2]],sources=original[SIDE[1]])
    sets,rows,moves = {},[],[]
    for method in POLICIES:
        observed,output,counts = evaluate(root,method,n,initial,ids,sp,hits,edges)
        if method==default and original!=observed:
            raise ValueError("Dispatch failed to reproduce default")
        for key,y in output.items():
            metrics,sets[method,key] = shared(y[sub],expected)
            rows.append(dict(seed=seed,taxa=n,policy=method,stage=key,**counts,**metrics))
    for a,b in combinations(POLICIES,2):
        for key in ("refined","candidates"):
            moves.append(dict(seed=seed,taxa=n,stage=key,before=a,after=b,
                              **compare(sets[a,key],sets[b,key])))
    return evidence,rows,moves


def run(name):
    if (task_cpus()!=1 or app.DEFAULT_COPY_SPLIT_MIN_DATASET_SPECIES!=BIN or
            shutil.disk_usage(REC).free<200*2**30):
        raise ValueError("Unexpected comparator or resources")
    pins = verify()
    dest = BASE/name
    dest.mkdir()
    evidence,layers,moves,clock = [],[],[],{}
    for i,seed in enumerate(data.panel.SEEDS):
        tag = f"p{i}"
        for code in ("R704","R751"):
            parent = code+"-"+tag
            row, = records(code+"_jobs",dataset=tag)
            if digest(BASE/parent/"verified.json")!=row["sha256"]:
                raise ValueError("Changed inputs")
            block_check(BASE,parent)
        saved = read(BASE/("R704-"+tag)/"verified.json")
        ref = bounds(data.reference(BASE/("R751-"+tag)/"raw",seed,48))
        for n in data.panel.SIZES:
            with timed(clock,f"{seed}_{n}"):
                item,stat,delta = scenario(dest,i,n,saved,ref)
                evidence.append(item)
                layers.extend(stat)
                moves.extend(delta)
    out = {"bindings.tsv":evidence,"layers.tsv":layers,"moves.tsv":moves}
    for k,items in out.items():
        table(dest/k,items)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset="all",script=digest(__file__),
          pins=pins,protocol=digest(HERE/"REFINEMENT_DIAGNOSTIC.md"),clock=clock,
          files={k:digest(dest/k) for k in out}))


if __name__=="__main__":
    run(sys.argv[1])
