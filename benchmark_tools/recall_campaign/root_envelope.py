"""R246b. Classify compatible proposed calls across tied or nearly optimal roots."""
from io import StringIO
from Bio import Phylo
import sys
import os

import numpy as np

import flow_trees as driver
import root_sensitivity as model
from speciation_blocks import read_family
from screen_graft import mapping
from screen_combine import cache
from common import REC,PHY,write,digest,read,timed
from report import table


def groups(v):
    order = np.argsort(v,kind="stable")
    keys, starts = np.unique(v[order],return_index=True)
    return {int(k):part for k,part in zip(keys,np.split(order,starts[1:]))}


def taxa(d):
    filenames = sorted(x.name for x in (d.root/"input").iterdir())
    tree = driver.pipeline.parse_species_tree(d.out/PHY/"species_tree.rooted.nwk",filenames)
    labels = {}
    for name in filenames:
        with (d.root/"input"/name).open() as f:
            gene = next(r for r in f if r.startswith(">"))[1:].split()[0]
        labels[int(d.sp[d.ids[gene]])] = driver.pipeline.canonical_species_name(name)
    return tree.tree,labels


def optimum(d,base,idx,genes,tree_sha,tree,labels):
    # An empty constraints tuple still enables the guarded midpoint selector.
    result = read_family(d,base,idx,genes,tree_sha)
    if result is None:
        raise ValueError("Missing tree")
    name = f"Family{idx:07d}"
    info = read(base/"checkpoints"/(name+".json"))
    raw = base/"gene_trees"/(name+".raw.nwk")
    if digest(raw)!=info["raw_tree_sha256"]:
        raise ValueError("Changed raw tree")
    choice = info["root_choice"]
    if choice not in ("midpoint","reference","reference_unresolved_midpoint"):
        raise ValueError("Unexpected root selection")
    seq = info["genes"]
    lookup = {k:labels[int(d.sp[d.ids[k]])] for k in seq}
    ref = driver.pipeline._root_external_gene_tree(raw.read_text(),driver.pipeline._gene_tokens(seq),
                species_tree=tree,gene_species=lookup)
    saved = ref.as_string(schema="newick",suppress_rooting=False,
               suppress_internal_node_labels=False,preserve_spaces=True).strip()
    target = (base/"gene_trees"/(name+".rooted.nwk")).read_text().strip()
    if choice!="midpoint" and target!=saved:
        raise ValueError("Reference root changed")
    optimal = Phylo.read(StringIO(saved),"newick")
    def split(t):
        return {frozenset(x.name for x in side.get_terminals()) for side in t.root.clades}
    return optimal,choice,split(optimal)==split(result)


def prepare(d,z,records,tree_sha,base,table_lca):
    # Keep only compatible pairs and fully explicit tree calls (not bypasses).
    use = z["local"] & z["tree"]
    keys = z["keys"][use.any(axis=1)]
    active = use[use.any(axis=1)]
    family = z["votes"][use.any(axis=1)]-1
    i,j = np.nonzero(active)
    if np.any(family[i,j]<0):
        raise ValueError("Absent proposal")
    v = family[i,j]
    by_family = groups(v)
    n_sets = len(model.SETS)
    support = np.zeros((len(keys),3,n_sets*2),np.uint16)
    denominator = np.zeros((len(keys),3,n_sets),np.uint16)
    report = []
    names = list(d.ids)
    tree,labels = taxa(d)
    for num,(idx,loc) in enumerate(sorted(by_family.items())):
        genes, arms = records[idx]
        raw,choice,equal = optimum(d,base,idx,genes,tree_sha,tree,labels)
        ids = {names[k]:pos for pos,k in enumerate(genes)}
        result,counts,details = model.score(raw,ids,d.sp[genes],table_lca)
        x,y = i[loc],j[loc]
        index = np.asarray(genes)
        left,right = np.divmod(keys[x],d.n)
        a,b = np.searchsorted(index,left),np.searchsorted(index,right)
        if (not np.array_equal(index[a],left) or not np.array_equal(index[b],right)
                or any(driver.MODES[k] not in arms for k in np.unique(y))
                or counts.max()>np.iinfo(np.uint16).max):
            raise ValueError("Mismatched tree")
        support[x,y] = result[a,b]
        denominator[x,y] = counts
        report.append(dict(**details,calls=len(np.unique(x)),genes=len(genes),choice=choice,equal=equal))
        if (num+1)%500==0:
            print("trees",num+1,len(by_family))
    positive = support[:,:,:n_sets]
    disjoint = support[:,:,n_sets:]
    if not np.array_equal(active,denominator[:,:,0]>0):
        raise ValueError("Unexplained call")
    stats = dict(eligible_trees=len(report),queried_pairs=len(keys),
                 replicated_arms=int(active.sum()),optimal_root_verified=sum(int(row["root_ok"]) for row in report),
                 midpoint=sum(row["choice"]=="midpoint" for row in report),
                 same_split=sum(row["equal"] for row in report),
                 roots_tested=sum(row["tested"] for row in report),
                 tied_trees=sum(int(row["ties_n"]>1) for row in report))
    for k,tag in enumerate(model.SETS):
        stats[tag+"_many"] = sum(int(row[tag+"_n"]>1) for row in report)
        stats[tag+"_strict"] = int((active&(positive[:,:,k]==denominator[:,:,k])).sum())
        stats[tag+"_disjoint"] = int((active&(disjoint[:,:,k]==denominator[:,:,k])).sum())
    return dict(keys=keys,active=active,support=support,denominator=denominator), stats


def run(dataset,dest):
    driver.validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"load"):
        d = driver.Input(dataset)
        z = cache(d,"R224","evidence")
        tree_sha = digest(d.out/PHY/"species_tree.rooted.nwk")
        base = REC/f"results/R223-{d.name}"
        if digest(base/"inputs.json")!=read(base/"verified.json")["files"]["inputs.json"]:
            raise ValueError("Modified roster")
        records = read(base/"inputs.json")["records"]
        lca = mapping(d)
    with timed(clock,"root_support"):
        out,report = prepare(d,z,records,tree_sha,base,lca)
        np.savez_compressed(dest/"roots.npz",**out)
        table(dest/"counts.tsv",[report])
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=d.name,
        clock=clock,code=digest(__file__),method=digest(model.__file__),
        species=tree_sha,source=digest(base/"verified.json"),
        origin=digest(REC/f"results/R224-{d.name}/verified.json"),
        files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
