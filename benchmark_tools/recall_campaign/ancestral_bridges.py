"""R921. Single-guide bridges between intact output groups. No reference labels."""
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import groupby

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from family_exchange import check, fracture, Product
from reference import contains, packed


LOCK = "3e57eb5bc2a621a7f4b59eb49c45f7156e1f974e4fc1bf00d23bb3e0acdb6394"
RULES = ("protein", "block", "incident", "any_hit", "speciation", "uncertain")
PRIMARY = "block"


def admitted(a, b):
    # Only changed candidate leaf sets matter. Remove entire A groups,
    # not individual copies, at either donor boundary.
    changed = fracture(b.candidate, a.candidate) | fracture(a.candidate, b.candidate)
    complete = ~(fracture(a.groups, b.candidate) | fracture(a.groups, b.groups))
    return changed, changed & complete


def directed(primary, b, keep):
    n = len(keep)
    x, y, w = primary
    if not x.shape == y.shape == w.shape or x.ndim != 1:
        raise ValueError("Inconsistent directed hits")
    pieces = []
    for start in range(0, len(x), 1000000):
        part = slice(start, start+1000000)
        q,t = x[part],y[part]
        if (np.any(q<0) or np.any(q>=n) or np.any(t<0) or np.any(t>=n)
                or np.any(w[part]<=0) or not np.isfinite(w[part]).all()):
            raise ValueError("Invalid primary hit")
        ok = keep[q] & keep[t] & (q != t) & (b.groups[q] == b.groups[t])
        pieces.append(q[ok].astype(np.int64)*n + t[ok])
    return np.unique(np.concatenate(pieces)) if pieces else np.empty(0, np.int64)


def support(left, right, groups, hits):
    """Smallest index accepting this complete high-confidence event."""
    n = len(groups)
    x, y = np.repeat(left,len(right)), np.tile(right,len(left))
    f, r = contains(hits,x*n+y), contains(hits,y*n+x)
    if not (f.any() or r.any()):
        return 4
    outgoing = np.unique(np.r_[x[f],y[r]])
    incoming = np.unique(np.r_[y[f],x[r]])
    total = len(left)+len(right)
    if min(len(outgoing),len(incoming)) == total:
        return 0
    blocks = len(np.unique(groups[np.r_[left,right]]))
    out, inc = np.unique(groups[outgoing]),np.unique(groups[incoming])
    if min(len(out),len(inc)) == blocks:
        return 1
    return 2 if len(np.union1d(out,inc)) == blocks else 3


def tree(rows, ids):
    """Read the gene sets and check the tree without relying on row order."""
    nodes, children, roots = {}, defaultdict(list), []
    for r in rows:
        key, parent = r["node_id"], r["parent_node_id"]
        genes = [ids[t] for t in r["genes"].split(",")]
        if not key or key in nodes or not genes or len(set(genes)) != len(genes):
            raise ValueError("Invalid node or leaf set")
        nodes[key] = (r,np.asarray(genes,np.int64))
        if parent:
            children[parent].append(key)
        else:
            roots.append(key)
    if len(roots)!=1 or not set(children)<=set(nodes):
        raise ValueError("Missing root or parent")
    events = []
    for node,(r,genes) in nodes.items():
        if r["pair_event"]=="leaf":
            if node in children or len(genes)!=1 or ids[node]!=genes[0]:
                raise ValueError("Malformed leaf")
            continue
        sides = [nodes[c][1] for c in children[node]]
        if (len(sides)<2 or not np.array_equal(np.sort(np.concatenate(sides)),np.sort(genes))):
            raise ValueError("Invalid event partition")
        events.append((r,sides))
    return nodes[roots[0]][1], events


def candidates(stream, ids, a, b, species, sizes, keep, tally):
    seen = np.zeros(len(species), bool)
    expected = np.bincount(b.candidate)[b.candidate]
    for family, rows in groupby(stream, key=lambda r:r["source_family"]):
        genes, events = tree(rows, ids)
        if (np.any(seen[genes]) or np.any(b.candidate[genes]!=b.candidate[genes[0]])
                or expected[genes[0]] != len(genes)):
            raise ValueError("Candidate leaf mismatch")
        seen[genes] = True
        tally["trees"] += 1
        if not keep[genes].any():
            continue
        tally["trees_with_kept"] += 1
        for record, sides in events:
            tally["internal"] += 1
            pair = record["pair_event"]
            if pair=="duplication":
                continue
            high = pair=="speciation"
            if (pair not in ("speciation","uncertain") or int(record["species_overlap_count"])
                    or record["event_confidence"]!=("high" if high else "medium")
                    or record["mapping_conflict"]!=("false" if high else "true")):
                raise ValueError("Unexpected reconciliation state")
            by_root = defaultdict(list)
            for side in sides:
                use = side[keep[side]]
                for root in np.unique(b.groups[use]):
                    by_root[root].append(use[b.groups[use]==root])
            for root, parts in by_root.items():
                if len(parts)!=2:
                    tally["not_binary"] += 1
                    continue
                left,right = parts
                if np.intersect1d(species[left],species[right]).size:
                    raise ValueError("Species overlap at positive donor event")
                if any(sizes[np.unique(a.groups[z])].sum()!=len(z) for z in parts):
                    tally["cuts_prior_group"] += 1
                    continue
                yield (family,record["node_id"],int(root)), left, right, high
    # Match family_requires_reconciliation. Bypassed families have no
    # speciation node to borrow, even if their pairs are high confidence.
    k = int(species.max())+1
    distinct = np.unique(b.candidate.astype(np.int64)*k + species)
    richness = np.bincount(distinct//k)[b.candidate]
    if not np.array_equal(seen,(richness>=2) & (richness<expected)):
        raise ValueError("Donor tree inventory")


def build(stream, ids, a, b, species, primary):
    check(a,species)
    check(b,species)
    changed, keep = admitted(a,b)
    hits = directed(primary,b,keep)
    tally = Counter(changed_genes=int(changed.sum()), kept_genes=int(keep.sum()), directed=len(hits))
    sizes = np.bincount(a.groups)
    digest = sha256()
    codes = [[] for _ in RULES]
    for key,left,right,high in candidates(stream, ids, a, b, species, sizes, keep, tally):
        new = packed(np.repeat(left,len(right)), np.tile(right,len(left)),len(species))
        if contains(a.pairs,new).any():
            raise ValueError("Prior call crosses preserved groups")
        if not contains(b.pairs,new).all():
            tally["not_delivered"] += 1
            continue
        rank = support(left,right,a.groups,hits) if high else 5
        digest.update(repr((key,rank,sorted(left.tolist()),sorted(right.tolist()))).encode()+b"\n")
        codes[rank].append(new)
    additions = np.empty(0, np.int64)
    for label, parts in zip(RULES,codes,strict=True):
        add = np.sort(np.concatenate([additions,*parts]))
        if np.any(add[1:]<=add[:-1]):
            raise ValueError("Nonunique supporting event")
        yield label, add, dict(tally, event_hash=digest.hexdigest(), added=len(add),
                               new_events=len(parts), new_pairs=len(add)-len(additions))
        additions = add


def combine(a, b, added, species):
    n = len(species)
    groups = a.groups
    k = int(groups.max())+1
    x, y = np.divmod(added,n)
    if (not contains(b.pairs,added).all() or contains(a.pairs,added).any()
            or np.any(groups[x]==groups[y]) or np.any(b.groups[x]!=b.groups[y])):
        raise ValueError("Invalid graft")
    graph = coo_matrix((np.ones(len(x),np.int64),(groups[x],groups[y])),shape=(k,k))
    merged = connected_components(graph,directed=False)[1][groups]
    result = Product(a.candidate,merged,np.sort(np.r_[a.pairs,added]))
    check(result,species)
    return result
