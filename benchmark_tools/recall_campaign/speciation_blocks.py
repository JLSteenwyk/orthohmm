"""R193. Reconstruct local speciation events from aligned, rooted gene trees."""
from dataclasses import dataclass
import os
import sys

from Bio import Phylo
import numpy as np

from common import REC, digest, read, timed, write
from copy_clock import intact
from reference import Dataset, contains, packed
from report import table
from screen_combine import cache
from screen_graft import mapping


@dataclass(frozen=True)
class Branch:
    genes: tuple
    taxa: frozenset
    location: int
    clean: bool


def events(tree,ids,sp,lca,leaves):
    """Only a complementary split maps both daughter LCAs strictly below their parent."""
    child={}
    state={}
    parent={}
    for node in tree.find_clades(order="postorder"):
        if node.is_terminal():
            g=ids[node.name]
            state[node]=Branch((g,),frozenset([sp[g]]),int(sp[g]),True)
            continue
        if len(node.clades)!=2:
            # Preserve unresolved nodes, without creating a new split. Their
            # descendants still define a location for evaluating ancestors.
            daughters=[state[x] for x in node.clades]
            tax=daughters[0].location
            for part in daughters[1:]:
                tax=int(lca[tax,part.location])
            state[node]=Branch(tuple(sorted(g for p in daughters for g in p.genes)),
                               frozenset.union(*(p.taxa for p in daughters)),tax,False)
            continue
        a,b=node.clades
        parent[a]=(node,b)
        parent[b]=(node,a)
        left,right=state[a],state[b]
        tax=int(lca[left.location,right.location])
        pure=tax not in (left.location,right.location)
        repeated=bool(left.taxa & right.taxa)
        if pure and repeated:
            raise ValueError("Inconsistent species mapping")
        state[node]=Branch(tuple(sorted(left.genes+right.genes)),left.taxa|right.taxa,tax,
                           left.clean and right.clean and (pure or repeated))
        if pure:
            child[node]=(left,right)
    if state[tree.root].genes!=tuple(sorted(leaves)):
        raise ValueError("Gene tree leaves changed")
    for node,(x,y) in child.items():
        parallel=extends=False
        if node in parent:
            up,sibling=parent[node]
            sister=state[sibling].taxa
            parallel=bool(x.taxa&sister) and bool(y.taxa&sister)
            extends=up in child
        # Exact local agreement is invariant to rotation and does not require an
        # identical gene-tree root above the parent of this event.
        signature=tuple(sorted((x.genes,y.genes)))
        yield signature,dict(clean=int(state[node].clean),parallel=int(parallel),
                 extends=int(extends),clades=min(len(x.taxa),len(y.taxa)),
                 richness=len(state[node].taxa),support=float(node.confidence or 0.),
                 size=len(state[node].genes))


def read_family(d,path,i,genes,tree_sha):
    key=f"Family{i:07d}"
    checkpoint=path/"checkpoints"/(key+".json")
    if not checkpoint.exists():
        if len(np.unique(d.sp[genes]))!=len(genes):
            raise ValueError("Missing tree with repeated species")
        return None
    meta=read(checkpoint)
    rooted=path/"gene_trees"/(key+".rooted.nwk")
    if (meta["rooted_tree_sha256"]!=digest(rooted) or meta["species_tree_sha256"]!=tree_sha
            or sorted(d.ids[g] for g in meta["genes"])!=sorted(genes)):
        raise ValueError("Modified alternative tree")
    return Phylo.read(rooted,"newick")


def expand(d,base,alternate,lca,tree_sha):
    src=REC/f"results/{base}-{d.name}"
    control=read(src/"verified.json")
    if digest(src/"records.json")!=control["files"]["records.json"]:
        raise ValueError("Changed family order")
    records=read(src/"records.json")
    if alternate:
        dest=REC/f"results/{alternate}-{d.name}"
        if (read(dest/"verified.json")["files"]["records.json"]!=control["files"]["records.json"]
                or read(dest/"records.json")!=records):
            raise ValueError("Mismatched alignments")
    skipped=0
    unresolved=[]
    rows=[]
    links=[]
    for i,genes in enumerate(records):
        tree=read_family(d,src,i,genes,tree_sha)
        other=read_family(d,dest,i,genes,tree_sha) if alternate else None
        if alternate and (tree is None)!=(other is None):
            raise ValueError("Different reconciliation eligibility")
        if tree is None:
            skipped+=1
            continue
        unresolved.extend(sum(len(x.clades)!=2 for x in t.get_nonterminals())
                          for t in (tree,other) if t is not None)
        repeated=dict(events(other,d.ids,d.sp,lca,genes)) if alternate else {}
        for signature,row in events(tree,d.ids,d.sp,lca,genes):
            x,y=map(np.array,signature)
            keys=packed(x[:,None],y,d.n).ravel()
            evidence=repeated.get(signature)
            rows.append(dict(**row,aligned=int(bool(evidence)),stable=int(bool(evidence and evidence["clean"])),
                       common=int(bool(evidence and evidence["parallel"])),area=len(keys)))
            links.append(keys)
    print(base,"families",len(records),"bypass",skipped,"splits",len(rows),
          "unresolved",sum(unresolved),"trees_with_unresolved",np.count_nonzero(unresolved),flush=True)
    return rows,links,skipped


def block_counts(which,values,total):
    return np.bincount(which[values],minlength=total)


def derive(n,g,splits,links,sets,previous,rbh):
    if not splits:
        raise ValueError("No complementary events")
    f={k:np.array([row[k] for row in splits]) for k in splits[0]}
    keys=np.concatenate(links)
    idx=np.repeat(np.arange(len(splits),dtype=np.int32),f["area"])
    order=keys.argsort()
    keys,idx=keys[order],idx[order]
    if np.any(np.diff(keys)<=0):
        raise ValueError("A pair has multiple MRCAs")
    x,y=np.divmod(keys,n)
    ng=len(splits)
    for prefix,batches in sets.items():
        shadow=np.full(n,-1,np.int64)
        for batch in batches:
            use=batch["family"]>=0
            if np.any(shadow[use]>=0):
                raise ValueError("Not disjoint partitions")
            shadow[use]=batch["roots"][use]
        shared=np.sort(np.concatenate([s["pairs"] for s in batches]))
        valid=intact(g,shadow)
        present=contains(shared,keys)&valid[x]&valid[y]&(shadow[x]==shadow[y])
        f[prefix]=block_counts(idx,present,ng)==f["area"]
    anchors=packed(rbh["x"],rbh["y"],n)
    strength,gap,copy,agree,conflict,_=rbh["evidence"].T
    seed=(strength>=1)&(gap>=.05)&(copy>=0.)
    for name,mask in (("reciprocal",strength>=0.),("seed",seed),("voted",seed&(agree>conflict))):
        f[name]=block_counts(idx,contains(np.sort(anchors[mask]),keys),ng)
    ok=g[x]!=g[y]
    # Single-copy islands already inserted all cross-pairs within each component.
    if np.any(contains(previous,keys)&ok):
        raise ValueError("New block would double-count a pair")
    f["new"]=block_counts(idx,ok,ng)
    return f,keys[ok],idx[ok]


def run(d,dest):
    dest.mkdir()
    clock={}
    with timed(clock,"inputs"):
        tree_sha=digest(d.out/"orthohmm_phylogeny/species_tree.rooted.nwk")
        lca=mapping(d)
        selected=cache(d,"R135","phy")
        rbh=cache(d,"R009","edges")
        batches=[("R010","R027"),("R036","R047")] if d.name=="qfo" else [("R010",None)]
        sets={"famsa":[cache(d,k,"calls") for k,_ in batches]}
        if batches[0][1]:
            sets["mafft"]=[cache(d,k,"calls") for _,k in batches]
    splits=[]
    links=[]
    skipped=0
    with timed(clock,"trees"):
        for base,alternate in batches:
            s,k,b=expand(d,base,alternate,lca,tree_sha)
            splits.extend(s)
            links.extend(k)
            skipped+=b
    with timed(clock,"identify"):
        f,keys,idx=derive(d.n,selected["groups"],splits,links,sets,selected["keys"],rbh)
        np.savez(dest/"blocks.npz",keys=keys,idx=idx,**f)
        report=[]
        valid=f["famsa"]&(f["new"]>0)
        for name,mask in [("strict_species",valid),("both_alignments",valid&(f["aligned"]>0)),
                          ("reciprocal",valid&(f["reciprocal"]>0)),("seed",valid&(f["seed"]>0)),
                          ("prior_duplication",valid&(f["parallel"]>0)),("clean",valid&(f["clean"]>0))]:
            report.append(dict(scope=name,blocks=int(mask.sum()),cross_pairs=int(f["area"][mask].sum()),
                               additional=int(f["new"][mask].sum()),skipped=skipped))
        table(dest/"summary.tsv",report)
    write(dest/"verified.json",dict(dataset=d.name,job=os.environ["SLURM_JOB_ID"],clock=clock,
          source=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(Dataset(sys.argv[1]),REC/"results"/sys.argv[2])
