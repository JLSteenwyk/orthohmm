"""Read production calls and serialize separately verified research predictions."""
from types import SimpleNamespace

import numpy as np
from Bio import Phylo

from common import PHY,WORKING,digest,labels,read,read_groups
from joint_scores import tab
import ancestry_trees as trees
import verify_edits as verify


PAIRS = "orthohmm_pairwise_orthologs.tsv"
GROUPS = "orthohmm_orthogroups.txt"


def read_native(path,ids,sp,taxa):
    n = len(ids)
    def codes():
        for r in tab(path):
            a,b = r["gene_a"],r["gene_b"]
            x,y = ids[a],ids[b]
            if ((taxa[sp[x]],taxa[sp[y]])!=(r["species_a"],r["species_b"]) or a>=b):
                raise ValueError("Unexpected species mapping or order")
            yield x*n+y if x<y else y*n+x
    calls = np.fromiter(codes(),np.int64)
    calls.sort()
    verify.sorted_ids(calls,n)
    return calls


def guide(folder,names,sp):
    """Match the input manifest to checkpoint species, independent of file order."""
    manifest = read(folder/"out"/PHY/"provenance_manifest.json")["input_proteomes"]
    m = int(sp.max())+1
    if len(manifest)!=m or {r["filename"] for r in manifest}!={p.name for p in (folder/"input").iterdir()}:
        raise ValueError("Input species do not match the guide")
    lookup = dict(zip(names,sp,strict=True))
    taxa = [None]*m
    for r in manifest:
        path = folder/"input"/r["filename"]
        if digest(path)!=r["sha256"]:
            raise ValueError("Different input from provenance")
        with path.open() as f:
            observed = {int(lookup.pop(line[1:].split()[0])) for line in f if line.startswith(">")}
        if len(observed)!=1:
            raise ValueError("Invalid species mapping")
        i = observed.pop()
        if i<0 or taxa[i] is not None or not r["taxon"]:
            raise ValueError("Repeated species index")
        taxa[i] = r["taxon"]
    if lookup or len(set(taxa))!=m:
        raise ValueError("Incomplete or duplicate taxa")
    with (folder/"out"/PHY/"species_tree.rooted.nwk").open() as f:
        parsed = trees.read_guide(Phylo.read(f,"newick"),taxa)
    return taxa,(parsed.left,parsed.right)


def load(folder,mode):
    out = folder/"out"
    cp = out/WORKING/"high_sensitivity_checkpoint"
    names = (cp/"gene_names.txt").read_text().splitlines()
    ids = {g:i for i,g in enumerate(names)}
    n = len(names)
    sp = np.load(cp/"gene_to_species.npy",allow_pickle=False)
    if (mode not in ("seq","phy") or n!=len(ids) or not n or sp.shape!=(n,) or
            int(sp.min())<0 or int(sp.max())>=n or (out/PHY).exists()!=(mode=="phy")):
        raise ValueError("Mismatched source index or configuration")
    original = labels(read_groups(out/GROUPS,ids,named=True),n)
    state = verify.Source(sp,original,np.arange(n,dtype=np.int32))
    taxa = []
    if mode=="phy":
        state.families = labels(read_groups(out/WORKING/"phylogeny_candidate_superfamilies.txt",ids),n)
        taxa,state.guide = guide(folder,names,sp)
        state.pairs = read_native(out/PHY/PAIRS,ids,sp,taxa)
        if len(state.pairs)!=read(out/PHY/"reconciliation_summary.json")["ortholog_pairs"]:
            raise ValueError("Incomplete native product")
    return SimpleNamespace(source=state,names=names,ids=ids,taxa=taxa)


def save(dest,observed,groups,pairs):
    """Research files only: do not overwrite or identify as native CLI products."""
    if observed.source.phy!=(pairs is not None):
        raise ValueError("Missing or unexpected pair product")
    names = observed.names
    order = np.argsort(groups,kind="stable")
    start = np.r_[0,np.bincount(groups).cumsum()]
    with (dest/"groups.txt").open("x") as f:
        for i,(a,b) in enumerate(zip(start,start[1:])):
            if b<=a:
                raise ValueError("Noncompact partition")
            f.write(f"Trial{i:07d}:\t"+"\t".join(names[k] for k in order[a:b])+"\n")
    if pairs is None:
        return
    n,sp,taxa = len(groups),observed.source.sp,observed.taxa
    with (dest/"pairs.tsv").open("x") as f:
        f.write("gene_a\tspecies_a\tgene_b\tspecies_b\n")
        for i in range(0,len(pairs),200000):
            x,y = np.divmod(pairs[i:i+200000],n)
            for j,k in zip(x,y,strict=True):
                if names[j]>names[k]:
                    j,k = k,j
                f.write(f"{names[j]}\t{taxa[sp[j]]}\t{names[k]}\t{taxa[sp[k]]}\n")


def double_check(dest,observed,groups,pairs):
    restored = labels(read_groups(dest/"groups.txt",observed.ids,named=True),len(groups))
    if not np.array_equal(groups,restored) or (dest/"pairs.tsv").exists()!=(pairs is not None):
        raise ValueError("Different saved prediction")
    if pairs is not None:
        stored = read_native(dest/"pairs.tsv",observed.ids,observed.source.sp,observed.taxa)
        if not np.array_equal(pairs,stored):
            raise ValueError("Altered native relationships")
