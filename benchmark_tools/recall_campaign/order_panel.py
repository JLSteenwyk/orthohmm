"""R485. Frozen-software evaluation only: matched taxon subsets and block order."""
from collections import Counter
import os
from pathlib import Path
import random
import sys
from unittest.mock import patch

from Bio import SeqIO
import burst_panel as model
from common import REC,HERE,digest,read,timed,write
from report import table

ROOT = REC/"simulation/order"
SEEDS = tuple(range(73264901,73264909))
DESIGN = ("single",)*24+("burst",)*24+("ancient",)*24
CONTEXTS = ((24,"plain"),(24,"moved"),(12,"plain"),(12,"moved"))


def rotate(seq):
    if len(seq)<3:
        raise ValueError("No three segments")
    split = 2*len(seq)//3
    return seq[split:]+seq[:split]


def lineages(t,seed):
    names = sorted(model.leaves(t))
    children = [set(model.leaves(c)) for c in t.children]
    if len(names)!=24 or len(set(names))!=24 or len(children)!=2:
        raise ValueError("Unexpected species tree")
    rng = random.Random(seed*10009)
    for _ in range(100):
        keep = set(rng.sample(names,12))
        if all(keep&c for c in children):
            return sorted(keep)
    raise ValueError("Could not sample both daughters")


def clades(t):
    names = sorted(model.leaves(t))
    if 3<=len(names)<=10:
        yield names
    for c in t.children:
        yield from clades(c)


def mark(t,history,seed):
    options = sorted(clades(t))
    if not options or tuple(h["kind"] for h in history)!=DESIGN:
        raise ValueError("Different event design")
    table_ = []
    moved = set()
    for i,h in enumerate(history):
        if h["index"]!=i or (h["kind"]=="single" and h["descendants"]):
            raise ValueError("Unverified control")
        subset = [] if h["kind"]=="single" else random.Random(10037*seed+i).choice(options)
        selected = {g for g,(x,_,_) in h["origins"].items() if x in subset}
        moved.update(selected)
        table_.append(dict(index=i,kind=h["kind"],tips=len(h["origins"]),moved=len(selected),
                           changed_taxa=",".join(subset) or "none"))
    return moved,table_


def restrict(truth,species,retained,files):
    roots = {}
    for family,genes in truth["families"].items():
        take = [g for g in genes if g in retained]
        if take:
            roots[family] = take
    pairs = [(a,b) for a,b in truth["ortholog_pairs"] if a in retained and b in retained]
    if (set(g for a in roots.values() for g in a)!=retained or
        sum(map(len,roots.values()))!=len(retained) or len(set(pairs))!=len(pairs)):
        raise ValueError("Incomplete reference")
    return dict(truth,species=species,extant_genes=len(retained),families=roots,
                ortholog_pairs=pairs,ortholog_pair_count=len(pairs),prepared_inputs=files)


def inputs(case):
    root = Path(case["input"])
    if digest(case["truth"])!=case["truth_sha256"]:
        raise ValueError("Modified truth")
    truth = read(case["truth"])
    result,genes = {},set()
    for info in truth["prepared_inputs"]:
        path = root.parent/info["path"]
        if (digest(path)!=info["sha256"] or path.parent!=root or path.stem in result or
                path.stat().st_size!=info["bytes"]):
            raise ValueError("Different proteome")
        parts = [(r.id,str(r.seq)) for r in SeqIO.parse(path,"fasta")]
        if len({g for g,_ in parts}-genes)!=len(parts) or not parts:
            raise ValueError("Duplicate gene or empty input")
        result[path.stem]=parts
        genes.update(g for g,_ in parts)
    if set(result)!=set(truth["species"]) or len(genes)!=truth["extant_genes"]:
        raise ValueError("Wrong input universe")
    return result


def derive(seed,size,condition,truth,seqs,species,moved):
    label = f"{condition}{size}_{seed}"
    folder = ROOT/str(seed)/label
    (folder/"input").mkdir(parents=True)
    files,retained = [],set()
    for s in species:
        path = folder/"input"/(s+".fasta")
        with path.open("x") as f:
            for g,v in seqs[s]:
                retained.add(g)
                w = rotate(v) if condition=="moved" and g in moved else v
                f.write(f">{g}\n{w}\n")
        files.append(dict(path=str(path.relative_to(folder)),sha256=digest(path),bytes=path.stat().st_size))
    result = restrict(truth,species,retained,files)
    target = folder/"truth.json"
    write(target,result)
    return dict(condition=condition+str(size),seed=seed,taxa=size,context=condition,parent=label,
          input=str(folder/"input"),truth=str(target),truth_sha256=digest(target),
          tree=truth["species_tree"],history=truth["chronology"],genes=len(retained),
          affected=len(moved&retained),families=len(result["families"]),pairs=result["ortholog_pair_count"])


def check(cases,history,moved,subset):
    if tuple((item["taxa"],item["context"]) for item in cases)!=CONTEXTS:
        raise ValueError("Order or size drift")
    full = inputs(cases[0])
    genes,pairs,families = {},set(),{}
    for i,item in enumerate(history):
        known,truth = model.independent(item["tree"])
        if set(item["origins"])!=known or genes.keys()&known:
            raise ValueError("Mismatched history")
        for g,(x,origin,_) in item["origins"].items():
            genes[g]=x
            families.setdefault(f"{i}.{origin}",set()).add(g)
        pairs.update(truth)
    for item in cases:
        sub = inputs(item)
        truth = read(item["truth"])
        expected = set(subset) if item["taxa"]==12 else set(genes.values())
        retain = {g for g,x in genes.items() if x in expected}
        target = {k:v&retain for k,v in families.items() if v&retain}
        allowed = {(a,b) for a,b in pairs if a in retain and b in retain}
        if (len(expected)!=item["taxa"] or set(sub)!=expected or target!={k:set(v) for k,v in truth["families"].items()}
                or set(map(tuple,truth["ortholog_pairs"]))!=allowed or len(allowed)!=item["pairs"]
                or len(retain)!=item["genes"] or len(retain&moved)!=item["affected"]):
            raise ValueError("Inconsistent paired truth")
        for x,ordered in sub.items():
            for (g,seq),(ref,orig) in zip(ordered,full[x],strict=True):
                split = len(seq)-2*len(seq)//3
                back = seq[split:]+seq[:split] if g in moved and item["context"]=="moved" else seq
                if g!=ref or genes[g]!=x or Counter(seq)!=Counter(orig) or back!=orig:
                    raise ValueError("Unmatched intervention")


def run(dest,size,index):
    if size!=24:
        raise ValueError("Use the full 24-taxon generator")
    dest.mkdir()
    seed = SEEDS[index]
    folder = ROOT/str(seed)
    clock = {}
    with patch.object(model,"LOCI",DESIGN),patch.object(model,"RATES",{"plain":.75}):
        first, = model.materialize(folder,size,seed,clock)
    tree = model.tree(size,random.Random(seed))
    if model.newick(tree)!=(folder/"species.nwk").read_text().strip():
        raise ValueError("Non-reproducible sampling tree")
    subset = lineages(tree,seed)
    history = read(folder/"histories.json")
    moved,events = mark(tree,history,seed)
    first.update(context="plain",affected=len(moved))
    seqs = inputs(first)
    truth = read(first["truth"])
    cases = [first]
    with timed(clock,"treatment"):
        for n,context in CONTEXTS[1:]:
            cases.append(derive(seed,n,context,truth,seqs,subset if n==12 else sorted(seqs),moved))
        check(cases,history,moved,subset)
    table(dest/"events.tsv",[dict(seed=seed,**v) for v in events])
    table(dest/"studies.tsv",[{k:v for k,v in r.items() if k not in ("input","truth")} for r in cases])
    write(dest/"verified.json",dict(dataset=f"x{size}p{index}",job=os.environ["SLURM_JOB_ID"],
          clock=clock,code=digest(__file__),engine=digest(model.__file__),subset=subset,
          scale=.75,model="WAG",pyvolve=model.pyvolve.__version__,numpy=model.np.__version__,
          dendropy=model.dendropy.__version__,cases=cases,files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1],int(sys.argv[2]),int(sys.argv[3]))
