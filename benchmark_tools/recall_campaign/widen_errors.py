"""R475. Locate rejected R472 additions by ancestral locus, never adjust the rule."""
from collections import Counter,defaultdict
import os
import sys
from itertools import combinations

import numpy as np
import widen_transfer as tr
from common import HERE,REC,WORKING,digest,read,timed,write
from panel import rows
from partial_review import source
from report import table


def attribute(before,after,sp,family,truth):
    members = defaultdict(list)
    prior = defaultdict(set)
    for i,(k,v) in enumerate(zip(before,after,strict=True)):
        members[v].append(i)
        prior[k].add(v)
    if any(len(x)!=1 for x in prior.values()):
        raise ValueError("Not a coarsening")
    parts = []
    for inds in members.values():
        labels = {before[i] for i in inds}
        if len(labels)==1:
            continue
        if len(labels)!=2:
            raise ValueError("Not a matching")
        z = Counter()
        for i,j in combinations(inds,2):
            if before[i]==before[j]:
                continue
            if sp[i]==sp[j]:
                raise ValueError("Shared species")
            if (i,j) in truth:
                if family[i]!=family[j]:
                    raise ValueError("Targets cross ancestral families")
                z["tp"]+=1
            else:
                z["between" if family[i]!=family[j] else "within"]+=1
        parts.append(z)
    return dict(tp=sum(v["tp"] for v in parts),within=sum(v["within"] for v in parts),
                between=sum(v["between"] for v in parts),joins=len(parts),
                impure=sum(v["within"]+v["between"]>0 for v in parts),
                largest=max((v["within"]+v["between"] for v in parts),default=0))


def run(dest):
    seal = tr.lock()
    if not any(r["advance"]=="False" for r in rows(HERE/"R472_gates.tsv")):
        raise ValueError("Only for transfer rejection")
    dest.mkdir()
    clock,parents,out = {},{},[]
    for j in rows(HERE/"R472_jobs.tsv"):
        label = j["dataset"]
        folder = REC/("results/R472-"+label)
        parents[label] = j["sha256"]
        rec = source(folder,parents[label])
        if rec["lock"]!=seal:
            raise ValueError("Changed screen")
        with timed(clock,label):
            for size in (24,40):
                path,stamp,items = tr.parent(int(label[1:]),size)
                if stamp!=rec["parents"][str(size)]:
                    raise ValueError("Different panel")
                for row in rows(folder/"scores.tsv"):
                    if int(row["taxa"])!=size:
                        continue
                    name = row["condition"]+"_"+row["seed"]
                    inp = items[name]
                    cp = path/name/"out"/WORKING/"high_sensitivity_checkpoint"
                    ids = {v:i for i,v in enumerate((cp/"gene_names.txt").read_text().splitlines())}
                    sp = np.load(cp/"gene_to_species.npy")
                    f = folder/name/"placements.npz"
                    if digest(f)!=row["projection"] or digest(inp["truth"])!=inp["truth_sha256"]:
                        raise ValueError("Invalid inputs")
                    data = read(inp["truth"])
                    truth = {tuple(sorted((ids[x],ids[y]))) for x,y in data["ortholog_pairs"]}
                    family = {ids[x]:k for k,a in data["families"].items() for x in a}
                    with np.load(f) as prediction:
                        stats = attribute(prediction["control"],prediction["challenger"],sp,family,truth)
                    if (stats["joins"]!=int(row["joins"]) or stats["tp"]!=int(row["d_tp"])
                           or stats["within"]+stats["between"]!=int(row["d_fp"])):
                        raise ValueError("Changed error counts")
                    out.append(dict(taxa=size,case=name,condition=row["condition"],seed=row["seed"],
                                    dP=row["d_precision"],**stats))
    if len({r["case"] for r in out})!=len(out) or len(out)!=40:
        raise ValueError("Incomplete evaluation")
    table(dest/"errors.tsv",out)
    write(dest/"verified.json",dict(dataset="audit",job=os.environ["SLURM_JOB_ID"],clock=clock,
          parents=parents,source=digest(__file__),files={"errors.tsv":digest(dest/"errors.tsv")}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
