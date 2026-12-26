"""R424. Local branch divergence relative to the inferred species path, without labels."""
from collections import defaultdict
import os
import sys

import numpy as np
from Bio import Phylo
from orthohmm.phylogeny import canonical_species_name

import local_reconcile as replay
from calibration_pairs import geometry
from common import REC,PHY,digest,timed,write
from graft import ancestral_table
from reference import contains
from relative_divergence import centers
from report import table
from teacher_data import Input


def distances(d,lca):
    guide = Phylo.read(d.out/PHY/"species_tree.rooted.nwk","newick")
    mapping = {}
    for f in (d.root/"input").iterdir():
        with f.open() as stream:
            k = next(x[1:].split()[0] for x in stream if x.startswith(">"))
            mapping[int(d.sp[d.ids[k]])] = canonical_species_name(f.name)
    if not np.array_equal(ancestral_table(guide,mapping),lca):
        raise ValueError("Different guide")
    names = [mapping[i] for i in range(len(mapping))]
    tips = {v.name:v for v in guide.get_terminals()}
    if sorted(names)!=sorted(tips):
        raise ValueError("Taxon mismatch")
    result = np.array([[guide.distance(tips[a],tips[b]) for b in names] for a in names])
    if (not np.allclose(result,result.T) or not np.isfinite(result).all() or np.any(result<0)
            or np.any(np.diag(result)>1e-10)):
        raise ValueError("Invalid guide branches")
    return result


def neighborhood(nodes,labels,species,lca):
    # Only strict speciation events can provide a rate for a neighbor.
    indices = {n:i for i,n in enumerate(nodes)}
    clusters = {}
    strict = np.zeros(len(nodes),bool)
    links = defaultdict(list)
    for i in reversed(range(len(nodes))):
        v = nodes[i]
        if v.is_leaf():
            clusters[v] = species[labels[v.taxon.label]]
            continue
        children = v.child_nodes()
        ancestors = [clusters[w] for w in children]
        u = ancestors[0]
        for w in ancestors[1:]:
            u = lca[u,w]
        clusters[v] = u
        strict[i] = u not in ancestors
        for child in children:
            if not child.is_leaf():
                j = indices[child]
                links[i].append(j)
                links[j].append(i)
    return strict,links


def background(i,neighbors,usable,separations,limit=5):
    pool = set()
    visited = {i}
    layer = {i}
    order = 0
    while layer and len(pool)<limit:
        order += 1
        layer = {v for u in layer for v in neighbors[u]}-visited
        visited.update(layer)
        pool.update(j for j in layer if usable[j])
    rates = separations[list(pool)]
    if not len(rates):
        return 0.,0,0
    return float(np.median(rates)),len(pool),order


def opportunities(tree,names,species,lca,path,x,y):
    ids = {k:i for i,k in enumerate(names)}
    nodes = list(tree.preorder_node_iter())
    anc,stats,dist,*_ = geometry(tree,ids,species)
    strict,links = neighborhood(nodes,ids,species,lca)
    # Multiple copies can generate many pairwise paths at a single event.
    # Preserve just its median for predictions elsewhere in the family.
    p,q = np.triu_indices(len(names),1)
    scale = path[species[p],species[q]]
    good = (scale>0)&(dist[p,q]>0)
    u = anc[p[good],q[good]]
    estimates,counts = centers(u,dist[p[good],q[good]]/scale[good],len(nodes))
    usable = strict & (counts>0) & (stats[:,0]==0)
    seen = np.arange(len(nodes))
    at = anc[x,y]
    if np.any(at<0) or np.any(stats[at,0]>0):
        raise ValueError("Not an inferred speciation")
    local = np.zeros((len(nodes),4))
    for i in np.unique(at):
        local[i,:3] = background(i,links,usable,estimates)
        others = estimates[usable & (seen!=i)]
        if len(others):
            local[i,3] = np.median(others)
    nearby,votes,radius,global_rate = local[at].T
    actual,expected = dist[x,y],path[species[x],species[y]]
    adjusted = np.divide(actual,expected,out=np.full(len(actual),-1.),where=expected>0)
    same = species[:,None]==species
    own = np.min(np.where(same,dist,np.inf),axis=1)
    competitor = np.minimum(own[x],own[y])
    if (not np.isfinite(adjusted).all() or not np.isfinite(local).all() or
            np.any(species[x]==species[y])):
        raise ValueError("Impossible calibration")
    valid = (expected>0)&(nearby>0)
    def relative(a,b):
        return np.divide(a,b,out=np.full(len(x),-1.),where=(expected>0)&(b>0))
    return dict(strict=strict[at],votes=votes.astype(np.int32),radius=radius.astype(np.int32),
                event=at.astype(np.int32),observed=adjusted,rate=nearby,
                local=relative(adjusted,nearby),global_rate=relative(adjusted,global_rate),
                split=relative(estimates[at],nearby),inside=actual<competitor,
                valid=valid)


def evidence(panels,sp,names,guide,path):
    stats = []
    fields = defaultdict(list)
    for j,(meta,tree,ids,genes,keys) in enumerate(panels):
        if tree is None:
            stats.append(dict(**meta,internal=False,pairs=0,strict=0,local=0))
            continue
        a,b = np.divmod(keys,len(names))
        if not np.array_equal(genes,np.sort(genes)):
            raise ValueError("Noncanonical genes")
        x,y = np.searchsorted(genes,a),np.searchsorted(genes,b)
        if not np.array_equal(np.asarray(genes)[x],a) or not np.array_equal(np.asarray(genes)[y],b):
            raise ValueError("Changed local labels")
        data = opportunities(tree,[names[g] for g in genes],sp[genes],guide,path,x,y)
        stats.append(dict(**meta,internal=True,pairs=len(keys),strict=int(data["strict"].sum()),
                     local=int(data["valid"].sum())))
        fields["keys"].append(keys)
        fields["source"].append(np.full(len(keys),j,np.int32))
        for k,v in data.items():
            fields[k].append(v)
    order = np.argsort(np.concatenate(fields["keys"]))
    return {k:np.concatenate(f)[order] for k,f in fields.items()},stats


def run(name,dest):
    replay.model.prior.validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"input"):
        d = Input(name)
        stamp,z = replay.model.inputs(name)
        names = list(d.ids)
        if not np.array_equal(d.sp,z["sp"]):
            raise ValueError("Species order")
        path = distances(d,z["lca"])
        depth = [0]*len(z["lca"])
        for node,kids in reversed(replay.model.postorder(z["lca"],len(path))):
            for c in kids:
                depth[c] = depth[node]+1
    with timed(clock,"quantify"):
        panels = replay.forest(name,z,names,depth)
        data,stats = evidence(panels,d.sp,names,z["lca"],path)
        if (not contains(z["tree"],data["keys"]).all() or np.any(np.diff(data["keys"])<=0) or
                len(z["tree"])!=sum(r["before"] for r in stats) or
                len(data["keys"])!=sum(r["before"] for r in stats if r["internal"])):
            raise ValueError("Partial inferred panel")
    with timed(clock,"write"):
        table(dest/"families.tsv",stats)
        np.savez_compressed(dest/"rates.npz",**data)
    write(dest/"verified.json",dict(dataset=name,input=stamp,clock=clock,job=os.environ["SLURM_JOB_ID"],
          code=digest(__file__),source=digest(replay.__file__),
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
