"""R348. Recoverability of species splits from whole-proteome HMM affinity alone."""
from collections import defaultdict
import io
import os
import sys

import dendropy
import numpy as np
from Bio import Phylo
from Bio.Phylo.TreeConstruction import DistanceMatrix,DistanceTreeConstructor

import guide_matrix as matrix
from orthohmm.phylogeny import root_tree_min_variance
from common import REC,digest,read,timed,write
from panel import rows
from partial_review import source,topology
from report import table

guide = matrix.prior.parent.guide
WORDS = ("geometric","query")
KINDS = ("observed","sparse","control","adjusted")


def affinities(raw,sp,self_scores):
    """Per query, maximize score separately in each proteome before aggregation."""
    n = len(sp)
    if (raw.shape!=(n,n) or self_scores.shape!=(n,) or self_scores.min()<=0
        or not np.array_equal(np.unique(sp),np.arange(int(sp.max())+1))):
        raise ValueError("Incomplete affinities")
    out = np.empty((2,n,int(sp.max())+1),float)
    norm = np.sqrt(self_scores.astype(float))
    for j in range(out.shape[2]):
        targets = np.flatnonzero(sp==j)
        # Gather rows in contiguous blocks to bound temporary storage.
        for start in range(0,n,512):
            block = slice(start,start+512)
            a = raw[block][:,targets]
            out[0,block,j] = (a/norm[targets]).max(axis=1)/norm[block]
            out[1,block,j] = a.max(axis=1)/self_scores[block]
    return np.clip(out,0,1)


def means(a,sp):
    m = a.shape[-1]
    if a.shape!=(len(WORDS),len(sp),m):
        raise ValueError("Wrong layout")
    b = np.stack([a[:,sp==i].mean(axis=1) for i in range(m)],axis=1)
    return (b+b.transpose(0,2,1))/2


def distances(store,sp):
    value = {k:means(v,sp) for k,v in store.items()}
    noise = value["control"]
    value["adjusted"] = np.clip((value["observed"]-noise)/np.maximum(1.-noise,1e-8),0.,1.)
    for kind in KINDS:
        for normalization,sim in zip(WORDS,value[kind],strict=True):
            for transform in ("linear","log"):
                d = 1-sim if transform=="linear" else -np.log(np.maximum(sim,1e-6))
                np.fill_diagonal(d,0)
                if not np.all(np.isfinite(d)) or np.any(d<0) or not np.array_equal(d,d.T):
                    raise ValueError("Invalid distance")
                yield kind,normalization,transform,d


def build(d,labels,order,outfile):
    n = len(labels)
    if len(set(labels))!=n or not np.array_equal(np.sort(order),np.arange(n)):
        raise ValueError("Taxon correspondence")
    dm = d[np.ix_(order,order)]
    ids = ["t"+str(i) for i in order]
    tree = DistanceTreeConstructor().nj(DistanceMatrix(ids,[r[:i+1].tolist() for i,r in enumerate(dm)]))
    for node in tree.find_clades():
        if not node.is_terminal():
            node.name = None
        node.branch_length = max(0.,node.branch_length or 0.)
    buffer = io.StringIO()
    Phylo.write(tree,buffer,"newick",format_branch_length="%.16g")
    actual = dendropy.Tree.get(data=buffer.getvalue(),schema="newick",rooting="force-unrooted")
    for taxon in actual.taxon_namespace:
        taxon.label = labels[int(taxon.label[1:])]
    rooted = root_tree_min_variance(actual)
    rooted.write(path=str(outfile),schema="newick",unquoted_underscores=True)


def predict(z,labels,order,dest):
    sp,observed = z["sp"],z["observed"]
    diag = observed.diagonal().astype(float)
    sparse = np.zeros_like(observed)
    x,y = z["x"],z["y"]
    sparse[x,y] = observed[x,y]
    vectors = {k:affinities(raw,sp,diag) for k,raw in (("observed",observed),("sparse",sparse),
                                                       ("control",z["control"]))}
    np.savez_compressed(dest/"vectors.npz",sp=sp,order=order,labels=np.array(labels),**vectors)
    cache = []
    for kind,norm,transform,d in distances(vectors,sp):
        filename = dest/f"{kind}_{norm}_{transform}.nwk"
        build(d,labels,order,filename)
        scale = 1 if transform=="linear" else -np.log(1e-6)
        packed = d[np.triu_indices(len(labels),1)]
        cache.append((filename,dict(kind=kind,normalization=norm,transform=transform,
            distances=len(packed),saturated=int(np.sum(packed>=scale-1e-15)),
            distinct=len(np.unique(packed)),median=float(np.median(packed)))))
    return cache


def one(r,ref,dest,clock):
    key = r["case"]
    folder = dest/key
    folder.mkdir()
    p = ref/(key+".npz")
    with timed(clock,key+"_inference"):
        if digest(p)!=r["sha256"]:
            raise ValueError("Wrong scores")
        root,status = matrix.prior.parent.parent.locate(r["stage"],key)
        _,seqs,species,_,taxa,names,sp,_,stamp = matrix.prior.parent.parent.load(root)
        if stamp!=r["source"] or status["status"]=="complete":
            raise ValueError("Input drift")
        z = dict(np.load(p))
        if not np.array_equal(z["sp"],sp) or z["observed"].size!=int(r["scores"]):
            raise ValueError("Unknown sequences")
        labels = [None]*len(taxa)
        # Do not use species labels, evolutionary position, or reference order to break ties.
        strings = [[] for _ in taxa]
        for i,k in enumerate(names):
            labels[sp[i]] = species[k]
            strings[sp[i]].append(seqs[k])
        order = np.array(sorted(range(len(taxa)),key=lambda i:sorted(strings[i])))
        if set(labels)!=set(taxa):
            raise ValueError("Wrong labels")
        cache = predict(z,labels,order,folder)
    with timed(clock,key+"_measure"):
        original = guide.truth_path(r)
        target = guide.pruned(original,taxa,folder/"truth.nwk")
        return [dict(case=key,stage=r["stage"],condition=r["condition"],seed=r["seed"],**tag,
                    **topology(target,estimated),origin=digest(original),
                    vectors=digest(folder/"vectors.npz")) for estimated,tag in cache]


def summarize(results):
    groups = defaultdict(list)
    for v in results:
        groups[v["kind"],v["normalization"],v["transform"]].append(v)
    if len(groups)!=16:
        raise ValueError("Missing settings")
    stats = []
    for (kind,norm,transform),values in sorted(groups.items()):
        if len(values)!=23 or len({v["case"] for v in values})!=23:
            raise ValueError("Missing histories")
        for taxon in (0,8,16,52):
            cohort = [v for v in values if not taxon or v["taxa"]==taxon]
            split = [r["split_recall"] for r in cohort]
            stats.append(dict(kind=kind,normalization=norm,transform=transform,taxa=taxon or "all",
                    cases=len(cohort),admitted=sum(r["topology_gate"] for r in cohort),minimum=min(split),
                    mean=float(np.mean(split)),clades=float(np.mean([r["clade_recall"] for r in cohort])),
                    saturated=sum(r["saturated"] for r in cohort),total=sum(r["distances"] for r in cohort)))
    return stats


def run(dest):
    matrix.validate()
    dest.mkdir()
    clock,results,parents = {},[],{}
    for i in range(matrix.SHARDS):
        folder = REC/f"results/R347b-p{i}"
        meta = source(folder)
        if meta["code"]!=digest(matrix.__file__) or meta["parent"]!=digest(matrix.PARENT/"verified.json"):
            raise ValueError("Wrong inputs")
        parents[folder.name] = digest(folder/"verified.json")
        for r in rows(folder/"inventory.tsv"):
            results.extend(one(r,folder,dest,clock))
    table(dest/"trees.tsv",results)
    table(dest/"summary.tsv",summarize(results))
    write(dest/"verified.json",dict(dataset="exposed",job=os.environ["SLURM_JOB_ID"],clock=clock,
           code=digest(__file__),parents=parents,files={p.name:digest(p) for p in dest.glob("*.tsv")}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
