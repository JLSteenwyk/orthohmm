"""R564a/b. Root-integrated event support on verified broad HMM tree topologies."""
import os
import sys
import time

import dendropy
import numpy as np

import giant_replay as giant
import event_margins as model
from common import REC, digest, read, timed, write
from orthohmm.phylogeny import canonical_species_name
from panel import rows
from report import table

ct = giant.gt.ct


def prepare(d, domain):
    if domain == "core":
        source = "R545"
        ctx,old,stamp = ct.load_roster(d)
        setup = ct.setup
        selected = [("R544b","pilot"), ("R544c","rest")]
        key,script = "trees", giant.evidence
    elif domain == "giant":
        source = "R558"
        ctx,old,stamp = giant.gt.roster(d)
        setup = giant.gt.settings_for
        selected, _ = giant.schedule(ctx, "full")
        key,script = "sources",giant
    else:
        raise ValueError("Invalid context")
    tree,_,_,species,settings = setup(d,stamp)
    receipt = REC/f"results/{source}-{d.name}/verified.json"
    checked = read(receipt)
    if (checked["dataset"] != d.name or checked["code"] != digest(script.__file__)
            or checked["roster"] != stamp or set(checked[key]) != {l for l,_ in selected}
            or checked.get("role","full") != "full"):
        raise ValueError("Not a completed tree replay")
    inventory = []
    names = list(d.ids)
    for label,part in selected:
        folder = REC/f"results/{label}-{d.name}"
        index,blocks = ct.roster(ctx,part)
        record = read(folder/"verified.json")
        if (digest(folder/"verified.json") != checked[key][label] or record["settings"] != settings or
                record["part"] != part or record["trees"] != len(index) or
                record["files"]["products.tsv"] != digest(folder/"products.tsv")):
            raise ValueError("Unknown source or settings")
        products = rows(folder/"products.tsv")
        for i,(b,(genes,_),r) in enumerate(zip(index,blocks,products,strict=True)):
            path = folder/"gene_trees"/f"Family{i:07d}.raw.nwk"
            if digest(path) != r["raw"] or i != int(r["index"]) or b != int(r["block"]):
                raise ValueError("Unrecognized topology")
            translated = np.array(sorted(genes,key=names.__getitem__), np.int64)
            inventory.append((label,b,translated,path))
    return inventory,tree.tree,species,old,digest(receipt)


def guide_indices(tree):
    nodes = list(tree.postorder_node_iter())
    ids = {node:i for i,node in enumerate(nodes)}
    guide = np.full((len(ids),2), -1, np.int64)
    tips = {}
    for i,node in enumerate(nodes):
        if node.is_leaf():
            label = str(node.taxon.label)
            if not label or label in tips:
                raise ValueError("Nonunique guide label")
            tips[label] = i
        elif node.num_child_nodes() != 2:
            raise ValueError("Nonbinary guide")
        else:
            guide[i] = [ids[u] for u in node.child_nodes()]
    return guide,tips


def assignment(d,lookup,species):
    a = np.full(int(d.sp.max())+1, -1, np.int64)
    for label, idx in d.ids.items():
        old = a[d.sp[idx]]
        code = lookup[canonical_species_name(species[label])]
        if old >= 0 and old != code:
            raise ValueError("Species mismatch")
        a[d.sp[idx]] = code
    if set(a) != set(lookup.values()) or len(set(a)) != len(a):
        raise ValueError("Incomplete guide")
    return a[d.sp]


def topology(raw, n):
    tree = dendropy.Tree.get(data=raw,schema="newick",preserve_underscores=True,rooting="force-unrooted")
    tokens = {f"g{i:08d}":i for i in range(n)}
    leaves = list(tree.leaf_node_iter())
    if len(leaves) != n or set(str(u.taxon.label) for u in leaves) != set(tokens):
        raise ValueError("Mismatched leaves")
    nodes = {u:tokens[str(u.taxon.label)] for u in leaves}
    for u in tree.preorder_node_iter():
        if not u.is_leaf():
            nodes[u] = len(nodes)
    edges = [(j,nodes[t.parent_node]) for t,j in nodes.items() if t.parent_node is not None]
    root = tree.seed_node
    if root.num_child_nodes() == 2:
        # Suppress just the arbitrary input root, not any real split.
        rid = nodes[root]
        edges = [(u,v) for u,v in edges if rid not in (u,v)]
        edges.append(tuple(nodes[x] for x in root.child_nodes()))
        edges = [(u-int(u>rid),v-int(v>rid)) for u,v in edges]
    elif root.num_child_nodes() != 3:
        return None
    if any(u is not root and not u.is_leaf() and u.num_child_nodes()!=2 for u in nodes):
        return None
    return edges


def evaluate(guide,species,ids,n,raw):
    links = topology(raw, len(ids))
    if not links:
        return None
    tree = model.build(guide,species[ids],links)
    lower = []
    stats = {}
    for i,(dup,loss) in enumerate(model.TURNOVER):
        weight,edges,z = model.marginal(tree,dup,loss)
        stats[f"largest_root_{i}"] = float(edges.max())
        stats[f"log_weight_{i}"] = float(z)
        lower.append(weight)
    combined = np.minimum.reduce(lower)
    a,b = np.nonzero(np.triu(combined >= .5, k=1))
    keys = np.minimum(ids[a],ids[b])*n+np.maximum(ids[a],ids[b])
    return keys, combined[a,b], stats


def run(ds, dest, domain):
    ct.ft.validate()
    dest.mkdir()
    clock = {}
    with timed(clock, "inputs"):
        d = ct.scope.ContextInput(ds)
        inventory,tree,species,old,stamp = prepare(d,domain)
        guide,lookup = guide_indices(tree)
        sp = assignment(d,lookup,species)
    with timed(clock,"marginals"):
        rows_out,parts,weights = [],[],[]
        active = np.zeros(d.n, bool)
        for i,(label,block,ids,raw) in enumerate(inventory):
            if active[ids].any() or len(np.unique(ids))!=len(ids):
                raise ValueError("Repeated observation")
            active[ids] = True
            start = time.monotonic()
            result = evaluate(guide,sp,ids,d.n,raw.read_text())
            if result is None:
                details,count = {},0
            else:
                keys,mass,details = result
                parts.append(keys)
                weights.append(mass)
                count = len(keys)
            rows_out.append(dict(source=label,block=block,genes=len(ids),resolved=result is not None,
                            pairs=count,seconds=time.monotonic()-start,**details))
            if i and i%500==0:
                print(i,len(inventory),flush=True)
        keys,weight = giant.evidence.merge(parts,weights)
        a,b = np.divmod(keys,d.n)
        if (not np.all(a<b) or np.any(sp[a]==sp[b]) or not np.all((weight>=.5)&(weight<=1.))
                or len(keys)!=sum(r["pairs"] for r in rows_out)):
            raise ValueError("Invalid speciation calls")
    with timed(clock, "write"):
        np.savez_compressed(dest/"weights.npz",keys=keys,weight=weight,active=active)
        table(dest/"families.tsv",rows_out)
        stats = dict(domain=domain,trees=len(rows_out),resolved=sum(r["resolved"] for r in rows_out),
                genes=int(active.sum()),pairs_50=len(keys),pairs_90=int((weight>=.9).sum()),
                pairs_99=int((weight>=.99).sum()),seconds=sum(r["seconds"] for r in rows_out))
        table(dest/"totals.tsv",[stats])
        print(stats,flush=True)
    ct.ft.validate()
    write(dest/"verified.json",dict(dataset=ds,job=os.environ["SLURM_JOB_ID"],clock=clock,
         source=stamp,domain=domain,models=model.TURNOVER,engine=digest(model.__file__),
         code=digest(__file__),files={f.name:digest(f) for f in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2],sys.argv[3])
