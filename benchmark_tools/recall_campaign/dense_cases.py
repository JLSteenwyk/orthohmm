"""Regenerate a published 48/49/50/51-taxon block from the portable evidence packet."""
import argparse
from dataclasses import replace
from pathlib import Path
import random
from unittest.mock import patch

import burst_panel as model
import order_panel as sampling
from common import digest, read
from validation_register import records


SIZES = (48,49,50,51)
SEEDS = tuple(range(73265301,73265309))
DESIGN = ("single",)*24 + ("burst",)*12 + ("ancient",)*24
BASE = model.history


def trim(tree, keep):
    if not tree.children:
        return tree if tree.label in keep else None
    return model.join(tree.label,tree.length,(trim(node,keep) for node in tree.children))


def event(tree,seed,index,kind):
    if kind!="ancient":
        return BASE(tree,seed,index,kind)
    # Encode two founder lineages independently of the research orchestration.
    rng = random.Random(10007*seed+index)
    species = sorted(model.leaves(tree))
    rng.shuffle(species)
    half = len(species)//2
    masks = (species[:half+len(species)//5],species[half:])
    stem = (.03,.30)[index%2]
    depth = 3+(index//2)%2
    roots, origins, desc = [],{},[]
    for side,mask in enumerate(masks):
        burst, tips, _, meta = BASE(tree,2*seed+side,3*index+depth-3,"burst")
        desc.append(meta["descendants"])
        keep = set(mask).union(desc[-1])
        copies = {k:(t,side,c) for k,(t,_,c) in tips.items() if t in keep}
        if not copies or origins.keys()&copies.keys():
            raise ValueError("Founder missing or non-unique")
        roots.append(trim(replace(burst,length=stem),copies))
        origins.update(copies)
    # Independently reconstruct positives from the retained copy labels.
    links = set()
    for a,b in model.combinations(sorted(origins),2):
        x,i,p = origins[a]
        y,j,q = origins[b]
        if x!=y and i==j and (p==q or p is None or q is None):
            links.add((a,b))
    info = dict(kind=kind,depth=depth,stem=stem,descendants=desc,
                sites=rng.randrange(150,451),rate=rng.uniform(.65,1.35))
    return model.join("D",0,roots),origins,links,info


def nested(species,seed):
    if len(species)!=51 or len(set(species))!=51 or seed not in SEEDS:
        raise ValueError("Not a published history")
    taxa = sorted(species)
    random.Random(seed+61128).shuffle(taxa)
    return {n:sorted(taxa[:n]) for n in SIZES}


def path(root,seed,n):
    if seed not in SEEDS or n not in SIZES:
        raise ValueError("Not a published block")
    return root/str(seed)/f"dense{n}_{seed}"


def verify(root,seed,n):
    folder = path(root,seed,n)
    label, = records("R703_studies",seed=str(seed),taxa=str(n))
    for file,key in ((folder/"truth.json","truth_sha256"),
                     (folder.parent/"histories.json","history"),(folder.parent/"species.nwk","tree")):
        if digest(file)!=label[key]:
            raise ValueError(("Unmatched input or truth",file))
    truth = read(folder/"truth.json")
    files = truth["prepared_inputs"]
    expected = {folder/entry["path"] for entry in files}
    if (len(expected)!=n or len(truth["species"])!=n or expected!=set((folder/"input").iterdir())
            or len(truth["ortholog_pairs"])!=int(label["pairs"]) or len(truth["families"])!=int(label["families"])
            or truth["extant_genes"]!=int(label["genes"]) or truth["species_tree"]!=label["tree"]
            or truth["chronology"]!=label["history"]):
        raise ValueError("Unexpected study population")
    for entry in files:
        f = folder/entry["path"]
        if f.stat().st_size!=entry["bytes"] or digest(f)!=entry["sha256"]:
            raise ValueError(("Changed FASTA",f))
    return label,truth


def generate(root,seed):
    base = path(root,seed,51).parent
    if base.exists():
        raise FileExistsError(base)
    with patch.object(model,"LOCI",DESIGN), patch.object(model,"history",event), \
            patch.object(model,"RATES",{"dense51":.85}):
        parent, = model.materialize(base,51,seed,{})
    _, truth = verify(root,seed,51)
    taxa = nested(truth["species"],seed)
    seqs = sampling.inputs(parent)
    with patch.object(sampling,"ROOT",root):
        for n in SIZES[:-1]:
            sampling.derive(seed,n,"dense",truth,seqs,taxa[n],set())
    for n in SIZES:
        label, current = verify(root,seed,n)
        if current["species"]!=taxa[n]:
            raise ValueError("Unmatched taxon sampling")
        print(label["condition"],label["genes"],label["pairs"],label["truth_sha256"])


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path,help="Output directory outside the archive")
    parser.add_argument("seed",type=int,choices=SEEDS)
    args = parser.parse_args()
    generate(args.root,args.seed)
