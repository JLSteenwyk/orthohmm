"""R359. Locked taxon affinities on a different, previously exposed panel."""
import os
import sys

import numpy as np
import orthohmm.orthohmm
import leidenalg._c_leiden
from marker_topology import truth_path
import guide_distance as guide
import marker_confirm as cli
from common import REC,WORKING,digest,read,task_cpus,timed,write
from marker_reach import load
from panel import rows
from partial_review import source,topology
from report import table

matrix = guide.matrix
METHODS = ("observed","sparse")
PRIOR = REC/"results/R291b-stress"
STABILITY = tuple(REC/f"results/R352-p{i}" for i in range(4))


def lock():
    matrix.validate()
    source(PRIOR)
    records = []
    for folder in STABILITY:
        source(folder)
        records.extend(rows(folder/"summary.tsv"))
    if len(records)!=46 or any(r["unstable"]!="0" or r["below_truth"]!="0" for r in records):
        raise ValueError("Missing stability")
    return dict(code=digest(__file__),model=digest(guide.__file__),engine=digest(matrix.en.__file__),
                scores=digest(matrix.__file__),prior=digest(PRIOR/"verified.json"),
                checks=[digest(p/"verified.json") for p in STABILITY])


def roster(index):
    prior = {r["case"]:r for r in rows(PRIOR/"attempts.tsv")}
    if len(prior)!=40:
        raise ValueError("Missing controls")
    for size in (32,64):
        for j in range(4):
            batch = REC/f"results/R291-x{size}p{j}"
            source(batch)
            sha = read(batch/"inputs.json")["identity"]
            for item in cli.cases(size,j,sha):
                r = prior.pop(item["parent"])
                if (int(item["seed"])+int(item["condition"]=="turnover")*2)%4!=index:
                    continue
                root = batch/"strict"/r["case"]
                if (int(r["taxa"])!=size or item["condition"]!=r["condition"] or
                    read(root/"status.json")["status"]!=r["strict"]):
                    raise ValueError("Wrong control")
                yield r,item,root
    if prior:
        raise ValueError("Missing simulations")


def distances(raw,sp,diag):
    # Exactly the query-linear entry of R348; the diagonal is from self alignment.
    a = guide.affinities(raw,sp,diag)[1]
    directional = np.stack([a[sp==i].mean(axis=0) for i in range(a.shape[1])])
    d = 1-(directional+directional.T)/2
    np.fill_diagonal(d,0)
    return d


def infer(root,work,cpu,clock):
    files,seqs,species,_,taxa,names,sp,_,stamp = load(root)
    cp = root/"out"/WORKING/"high_sensitivity_checkpoint"
    ids,owner,x,y,s = matrix.prior.parent.parent.load_accuracy_checkpoint(cp)
    if list(ids)!=names or not np.array_equal(owner,sp):
        raise ValueError("Incorrect order")
    labels = [None]*len(taxa)
    strings = [[] for _ in taxa]
    for i,key in enumerate(names):
        labels[sp[i]] = species[key]
        strings[sp[i]].append(seqs[key])
    order = np.array(sorted(range(len(taxa)),key=lambda i:sorted(strings[i])))
    if set(labels)!=set(taxa):
        raise ValueError("Wrong taxon names")
    with timed(clock,work.name+"_dense"):
        en = matrix.en
        db = matrix.prior.data(names,root)
        profiles = en.build_profiles_batch(db,en.get_matrix("BLOSUM62"),en.get_background_freqs("BLOSUM62"))
        dense = matrix.all_scores(profiles,db,cpu)
        diag = dense.diagonal().astype(float)
        if np.any(diag<=0) or not np.array_equal(matrix.checkpoint_scores(dense,x,y,db.lengths),s):
            raise ValueError("Primary mismatch")
        sparse = np.zeros_like(dense)
        sparse[x,y] = dense[x,y]
    n = len(names)
    with timed(clock,work.name+"_guide"):
        for label,raw in zip(METHODS,(dense,sparse),strict=True):
            d = distances(raw,sp,diag)
            np.save(work/(label+".npy"),d)
            guide.build(d,labels,order,work/(label+".nwk"))
        write(work/"labels.json",dict(labels=labels,order=order.tolist()))
    return dict(genes=n,comparisons=n*n,hits=len(s),source=stamp)


def run(dest,index):
    ref = lock()
    cpu = task_cpus()
    dest.mkdir()
    records,clock = [],{}
    proof = {}
    for r,item,root in roster(index):
        key = r["case"]
        work = dest/key
        work.mkdir()
        meta = infer(root,work,cpu,clock)
        with timed(clock,key+"_topology"):
            record = dict(case=key,stage=f"marker{r['taxa']}",condition=r["condition"],
                          seed=r["seed"],status=r["strict"])
            target = truth_path(record)
            for label in METHODS:
                score = topology(target,work/(label+".nwk"))
                if score["truth_tree"]!=r["truth_tree"] and r["truth_tree"]!="NA":
                    raise ValueError("Reference mismatch")
                records.append(dict(**record,method=label,**meta,**score))
            proof.update({str(p.relative_to(dest)):digest(p) for p in work.iterdir()})
    if ref!=lock():
        raise ValueError("Source changed")
    table(dest/"trees.tsv",records)
    proof["trees.tsv"] = digest(dest/"trees.tsv")
    write(dest/"verified.json",dict(dataset=f"p{index}",job=os.environ["SLURM_JOB_ID"],clock=clock,
          lock=ref,files=proof))


def choice(records):
    complete = {(k,r["case"]) for r in records for k in METHODS}
    for r in records:
        complete.remove((r["method"],r["case"]))
    if len(records)!=80 or complete:
        raise ValueError("Wrong panel")
    for method in METHODS:
        group = [r for r in records if r["method"]==method and r["status"]!="complete"]
        if len(group)!=35:
            raise ValueError("Incomplete refusals")
        if all(r["topology_gate"]=="True" for r in group):
            return method
    return None


if __name__=="__main__":
    run(REC/"results"/sys.argv[1],int(sys.argv[2]))
