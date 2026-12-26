"""R464. Stress two ancestral lineages with independent lineage-specific expansions."""
from dataclasses import replace
import os
import random
import sys
from unittest.mock import patch

import numpy as np

import lineage_transfer as selected
from common import HERE,REC,digest,read,timed,write
from panel import rows
from partial_review import source
from report import table

panel = selected.controls.design.panel
original = panel.history
SEEDS = {24:tuple(range(73264701,73264707)),44:tuple(range(73264801,73264807))}
DESIGN = ("single",)*24+("burst",)*12+("ancient",)*24


def ready():
    policy = selected.lock()
    seals = {}
    for study in ("R459","R460"):
        for job in rows(HERE/(study+"_jobs.tsv")):
            folder = REC/f"results/{study}-{job['dataset']}"
            if source(folder,job["sha256"])["choice"]!=policy:
                raise ValueError("Different precursor")
            seals[folder.name] = job["sha256"]
    if len(seals)!=4 or any(v["qualified"]!="True" for v in rows(HERE/"R459_gates.tsv")):
        raise ValueError("Missing lineage validation")
    return dict(policy=policy,inputs=seals,generator=digest(__file__),ancestry=digest(panel.__file__))


def prune(node,retained):
    if not node.children:
        return node if node.label in retained else None
    return panel.join(node.label,node.length,[prune(c,retained) for c in node.children])


def history(tree,seed,idx,kind):
    if kind!="ancient":
        return original(tree,seed,idx,kind)
    rng = random.Random(seed*10007+idx)
    taxa = sorted(panel.leaves(tree))
    rng.shuffle(taxa)
    shared = len(taxa)//5
    kept = [set(taxa[:len(taxa)//2+shared]),set(taxa[len(taxa)//2:])]
    stem = .03 if idx%2==0 else .30
    # Use disjoint random streams for each founder and balance copy depths
    # across both stem lengths in the same species history.
    roots,targets = [],[]
    members,pairs = {},set()
    for i in range(2):
        model,desc,calls,card = original(tree,seed*2+i,idx*3+((idx//2)%2),"burst")
        targets.append(card["descendants"])
        roster = kept[i]|set(card["descendants"])
        retained = {k for k,(t,_,_) in desc.items() if t in roster}
        node = prune(replace(model,length=stem),retained)
        if node is None or not retained or members.keys()&retained:
            raise ValueError("Empty or colliding lineages")
        roots.append(node)
        members.update({g:(t,i,track) for g,(t,_,track) in desc.items() if g in retained})
        pairs.update((a,b) for a,b in calls if a in retained and b in retained)
    answer = panel.join("D",0,roots)
    return answer,members,pairs,dict(kind=kind,stem=stem,depth=3+(idx//2)%2,descendants=targets,
                                    sites=rng.randrange(150,451),rate=rng.uniform(.65,1.35))


def verify(history):
    for i,item in enumerate(history):
        genes = item["origins"]
        members,pairs = panel.independent(item["tree"])
        if item["index"]!=i or item["kind"]!=DESIGN[i] or set(genes)!=members:
            raise ValueError("Mislabeled history")
        ancestors = sorted({v[1] for v in genes.values()})
        if ancestors!=([0,1] if DESIGN[i]=="ancient" else [0]):
            raise ValueError("Wrong root count")
        allowed = set()
        for x,y in panel.combinations(sorted(members),2):
            a,origin,p = genes[x]
            b,other,q = genes[y]
            if a!=b and origin==other and (p is None or q is None or p==q):
                allowed.add((x,y))
        if pairs!=allowed:
            raise ValueError("Serialized data and copy identities disagree")
        yield dict(locus=i,kind=item["kind"],genes=len(genes),pairs=len(pairs),stem=item.get("stem"),
                   depth=item["depth"],origins=len(ancestors),length=item["sites"],taxa=len({v[0] for v in genes.values()}))


def run(dest,size,i):
    stamp = ready()
    seed = SEEDS[size][i]
    place = panel.ROOT/str(seed)
    clock = {}
    dest.mkdir()
    with patch.object(panel,"history",history),patch.object(panel,"LOCI",DESIGN):
        cases = panel.materialize(place,size,seed,clock)
    data = read(place/"histories.json")
    if len(data)!=len(DESIGN):
        raise ValueError("Incomplete loci")
    records = list(verify(data))
    selected.controls.study.paired(*(read(r["truth"]) for r in cases))
    if any(r["genes"]!=sum(v["genes"] for v in records) or r["pairs"]!=sum(v["pairs"] for v in records)
           or r["families"]!=sum(v["origins"] for v in records) for r in cases):
        raise ValueError("Different common materialization")
    table(dest/"loci.tsv",records)
    table(dest/"studies.tsv",[{k:v for k,v in r.items() if k not in ("input","truth")} for r in cases])
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],clock=clock,dataset=f"x{size}p{i}",
        design=stamp,model="WAG",cases=cases,dendropy=panel.dendropy.__version__,numpy=np.__version__,
        pyvolve=panel.pyvolve.__version__,files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1],int(sys.argv[2]),int(sys.argv[3]))
