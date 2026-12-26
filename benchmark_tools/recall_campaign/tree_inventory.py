"""R514. Match OF3 raw trees to unrefined partitions, not final orthogroups.

This is a research-only, reference-blind attribution exercise. Neither these
searches nor these trees are inputs to OrthoHMM's production method.
"""
from pathlib import Path
import io
import os
import sys

import numpy as np
from Bio import Phylo
import orthohmm.orthohmm
import leidenalg._c_leiden
from orthohmm.phylogeny import canonical_species_name,parse_species_tree
from common import HERE,REC,WORKING,PHY,frozen,digest,read,timed,write
from stress_cli import validate
from benchmark_tools.audit_ob_orthofinder_provenance import species_ids
from benchmark_tools.orthofinder_mcl_to_orthogroups import load_sequence_ids,iter_mcl_clusters
from report import table

MANIFEST=HERE.parent/"results/hillclimb_campaign_completion_audit_20261016/orthofinder_group_stage_memberships.json"
SETS={"ob":"OrthoBench","qfo":"QfO","three":"ThreeKingdoms"}


def original(dataset):
    claim=read(MANIFEST)["rows"][SETS[dataset]]
    paths=[]
    for record in claim["checked"]:
        path=Path(record["path"])
        if digest(path)!=record["sha256"]:
            raise ValueError("Archive changed")
        paths.append(path)
    ids=load_sequence_ids(paths[0])
    taxa=species_ids(paths[1])
    root=frozen(dataset)
    cp=root/"out"/WORKING/"high_sensitivity_checkpoint"
    genes=(cp/"gene_names.txt").read_text().splitlines()
    sp=np.load(cp/"gene_to_species.npy")
    names={v:i for i,v in enumerate(genes)}
    if not len(ids)==len(genes)==len(names)==len(sp) or set(ids.values())!=names.keys():
        raise ValueError("Different protein universe")
    if {f.name for f in (root/"input").iterdir()}!=set(taxa.values()):
        raise ValueError("Different taxa")
    token={k:names[v] for k,v in ids.items()}
    bins={(int(k.split("_")[0]),int(sp[v])) for k,v in token.items()}
    if (len(bins)!=len(taxa) or {a for a,b in bins}!=set(taxa)
        or {b for a,b in bins}!=set(range(len(taxa)))):
        raise ValueError("Inconsistent owners")
    convert={a:b for a,b in bins}
    label=[None]*len(taxa)
    for a,b in bins:
        label[b]=canonical_species_name(taxa[a])
    folder=paths[0].parent
    ofpath=folder/"SpeciesTree_rooted_ids.txt"
    ohpath=root/"out"/PHY/"species_tree.rooted.nwk"
    species=parse_species_tree(ofpath,[str(s) for s in taxa]).tree
    for leaf in species.leaf_node_iter():
        leaf.taxon.label=label[convert[int(leaf.taxon.label)]]
    alt=parse_species_tree(ohpath,list(taxa.values())).tree
    return (folder,genes,sp,label,token,paths[3],claim["mcl_groups"],species,alt,
            dict(provenance=digest(MANIFEST),guide=digest(ofpath),sensitivity=digest(ohpath),
                 groups=digest(paths[3]),ids=digest(paths[0]),taxa=digest(paths[1]),
                 order=digest(cp/"gene_names.txt"),owners=digest(cp/"gene_to_species.npy")))


def assign(groups,token,sp):
    family=np.full(len(sp),-1,np.int32)
    sizes,rich=[],[]
    for i,g in enumerate(groups):
        loc=[token[j] for j in g]
        if not loc or len(set(loc))!=len(g) or np.any(family[loc]>=0):
            raise ValueError("Duplicated MCL entry")
        family[loc]=i
        sizes.append(len(loc))
        rich.append(len(np.unique(sp[loc])))
    if (family<0).any():
        raise ValueError("Missing MCL genes")
    return family,np.array(sizes),np.array(rich)


def map_tree(newick,token,groups,sizes):
    tree=Phylo.read(io.StringIO(newick),"newick")
    genes=[token[t.name] for t in tree.get_terminals()]
    if not genes or len(genes)!=len(set(genes)):
        raise ValueError("Invalid leaf set")
    f=groups[genes]
    if np.any(f!=f[0]) or sizes[f[0]]!=len(f):
        raise ValueError("Tree not identical to upstream group")
    return int(f[0])


def classify(size,rich,trees):
    needs=(size>=3)&(rich>=2)&(size>rich)
    missing=needs&(trees<0)
    return needs,missing


def run(dataset,dest):
    validate()
    dest.mkdir()
    clock={}
    with timed(clock,"inventory"):
        folder,genes,sp,labels,tokens,path,count,tree,alt,stamp=original(dataset)
        group,size,rich=assign(iter_mcl_clusters(path),tokens,sp)
        if len(size)!=count:
            raise ValueError("Different group count")
    with timed(clock,"trees"):
        numbers=np.full(count,-1,np.int32)
        evidence=[]
        for p in sorted((folder/"Trees_ids").iterdir()):
            if not p.is_file() or not p.stem.startswith("OG") or p.suffix!=".txt":
                raise ValueError("Unexpected tree file")
            num=int(p.stem[2:])
            if p.name!=f"OG{num:07d}.txt" or num<0:
                raise ValueError("Bad file name")
            idx=map_tree(p.read_text(),tokens,group,size)
            if numbers[idx]>=0:
                raise ValueError("Repeated source tree")
            numbers[idx]=num
            evidence.append(dict(tree=num,source=idx,size=int(size[idx]),sha=digest(p)))
        table(dest/"trees.tsv",evidence)
        np.savez_compressed(dest/"source.npz",family=group,size=size,richness=rich,numbers=numbers)
    with timed(clock,"report"):
        needs,missing=classify(size,rich,numbers)
        present=numbers>=0
        summary=[]
        for name,scope in (("all",size>0),("one_taxon",rich==1),("single_copy",(rich>=2)&(rich==size)),
                  ("multi_copy",needs),("under_4",needs&(size<4)),("4_to_200",needs&(size>=4)&(size<=200)),
                  ("201_to_1000",needs&(size>200)&(size<=1000)),("over_1000",needs&(size>1000))):
            use=scope&present
            summary.append(dict(scope=name,groups=int(scope.sum()),proteins=int(size[scope].sum()),
                      largest=int(size[scope].max(initial=0)),trees=int(use.sum()),with_tree=int(size[use].sum()),
                      nonaligned_numbers=int((use&(numbers!=np.arange(len(size)))).sum()),
                      missing_required=int((scope&missing).sum()),missing_genes=int(size[scope&missing].sum())))
        table(dest/"census.tsv",summary)
        print(summary[0],flush=True)
    write(dest/"verified.json",dict(dataset=dataset,job=os.environ["SLURM_JOB_ID"],clock=clock,
              source=stamp,code=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
