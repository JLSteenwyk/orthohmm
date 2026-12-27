"""R583. Overlap of false and true additions from R472 and R580. No re-selection."""
from collections import Counter,defaultdict
from itertools import combinations
import os
import sys

import numpy as np

from common import HERE,REC,WORKING,digest,equivalent,read,timed,write
import influence_transfer as tr
from panel import rows
from partial_review import source
from report import table


def parts(before, after, sp, family, truth):
    """Yield metrics of complete joins and all ordered-canonical new pairs."""
    blocks,owner = defaultdict(list),{}
    for i,(a,b) in enumerate(zip(before,after,strict=True)):
        if owner.setdefault(a,b)!=b:
            raise ValueError("Not a coarsening")
        blocks[b].append(i)
    for members in blocks.values():
        originals = Counter(int(before[i]) for i in members)
        if len(originals)==1:
            continue
        copies = Counter(int(sp[i]) for i in members)
        counts = Counter()
        additions = set()
        for i,j in combinations(members,2):
            if before[i]==before[j]:
                continue
            if sp[i]==sp[j]:
                raise ValueError("Source species overlap")
            key = i,j
            if key in truth:
                if family[i]!=family[j]:
                    raise ValueError("Positive across origins")
                counts["tp"]+=1
            else:
                counts["within" if family[i]==family[j] else "between"]+=1
            additions.add(key)
        record = dict(units=len(originals),genes=len(members),species=len(copies),
                repeated=sum(n>1 for n in copies.values()),max_copy=max(copies.values()),
                min_source=min(originals.values()),max_source=max(originals.values()),
                origins=len({family[i] for i in members}),tp=counts["tp"],
                within=counts["within"],between=counts["between"])
        yield record,additions


def contrast(assignments, sp, family, truth, scores):
    table, added = [], {}
    for method,after in assignments.items():
        if method=="control":
            continue
        pairs = set()
        for item,new in parts(assignments["control"],after,sp,family,truth):
            if pairs & new:
                raise ValueError("Repeated product")
            pairs |= new
            table.append(dict(method=method,**item))
        if len(pairs&truth)!=int(scores[method]["d_tp"]) or len(pairs-truth)!=int(scores[method]["d_fp"]):
            raise ValueError("Different added pair counts")
        added[method] = pairs
    summary = []
    for a,b in combinations(sorted(added),2):
        common = added[a]&added[b]
        summary.append(dict(left=a,right=b,left_tp=len(added[a]&truth),left_fp=len(added[a]-truth),
                right_tp=len(added[b]&truth),right_fp=len(added[b]-truth),
                both_tp=len(common&truth),both_fp=len(common-truth)))
    return table, summary


def one_block(j, joins, paired):
    tag = f"p{j}"
    folders = {}
    stamps = {}
    records = {}
    for run in ("R472","R580"):
        folder = REC/f"results/{run}-{tag}"
        job, = (r for r in rows(HERE/f"{run}_jobs.tsv") if r["dataset"]==tag)
        record = source(folder,job["sha256"])
        f = folder/("scores.tsv" if run=="R472" else "cases.tsv")
        for r in rows(f):
            key = r["condition"]+"_"+r["seed"],r.get("policy","wide")
            if key in records:
                raise ValueError("Duplicate scores")
            records[key] = r
        folders[run] = folder,record
        stamps[run] = job["sha256"]
    for size in (24,40):
        root,prior,items = tr.histories.parent(j,size)
        if any(info["parents"][str(size)]!=prior for _,info in folders.values()):
            raise ValueError("Different histories")
        for row in rows(root/"attempts.tsv"):
            name = row["case"]
            scores = {k:records.pop((name,k)) for k in ("wide","rank1","cheap")}
            info = items[name]
            if digest(info["truth"])!=info["truth_sha256"] or digest(root/name/"audit.json")!=row["audit"]:
                raise ValueError("Changed labels")
            cp = root/name/"out"/WORKING/"high_sensitivity_checkpoint"
            ids = {v:i for i,v in enumerate((cp/"gene_names.txt").read_text().splitlines())}
            sp = np.load(cp/"gene_to_species.npy")
            data = read(info["truth"])
            truth = {tuple(sorted((ids[x],ids[y]))) for x,y in data["ortholog_pairs"]}
            family = {ids[x]:k for k,a in data["families"].items() for x in a}
            f = folders["R580"][0]/name/"groups.npz"
            old = folders["R472"][0]/name/"placements.npz"
            if (digest(old)!=scores["wide"]["projection"] or
                    any(digest(f)!=scores[k]["projection"] for k in tr.CODES)):
                raise ValueError("Changed prediction")
            with np.load(f) as new, np.load(old) as prev:
                if not equivalent(new["control"],prev["control"]):
                    raise ValueError("Changed control")
                cur,overlap = contrast(dict(**new,wide=prev["challenger"]),sp,family,truth,scores)
            frame = dict(taxa=size,condition=row["condition"],seed=row["seed"])
            joins.extend(dict(**frame,**item) for item in cur)
            paired.extend(dict(**frame,**item) for item in overlap)
    if records:
        raise ValueError("Missing history")
    return stamps


def run(dest):
    if any(r["advance"]!="False" for r in rows(HERE/"R581_decision.tsv")):
        raise ValueError("Only for rejected policies")
    dest.mkdir()
    joins,paired,stamps,clock = [],[],{},{}
    for j in range(4):
        with timed(clock,str(j)):
            stamps[str(j)] = one_block(j,joins,paired)
    if len(paired)!=120:
        raise ValueError("Incomplete panel")
    table(dest/"joins.tsv",joins)
    table(dest/"paired.tsv",paired)
    write(dest/"verified.json",dict(dataset="audit",job=os.environ["SLURM_JOB_ID"],
        clock=clock,code=digest(__file__),parents=stamps,files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
