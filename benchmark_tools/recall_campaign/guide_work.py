"""R925. Necessary conditions before aligning the single-guide donor."""
from dataclasses import dataclass

import numpy as np

from family_exchange import Product, check, partition, fracture, fingerprint, route

LOCK = "a1d0f837b77bb61ac03c9043f8d99db457dfaa40e92c44b2280f6b800c940eaa"


def projected(candidates, species):
    """Projected tree inventory, accounting for the canonical bypass."""
    width = int(species.max())+1
    hist = np.bincount(candidates)
    sample = np.unique(candidates.astype(np.int64)*width+species)
    richness = np.bincount(sample//width)
    return ((richness>=2) & (richness<hist))[candidates]


def components(labels, include):
    idx = np.flatnonzero(include)
    if not len(idx):
        return
    pos = idx[np.argsort(labels[idx],kind="stable")]
    for genes in np.split(pos, np.flatnonzero(np.diff(labels[pos]))+1):
        yield genes


def mutually_open(genes, species, occupied):
    """Compatible partners need not currently occur in a common gene tree."""
    if len(genes)<2:
        return False
    taxa, rank = np.unique(species[genes],return_inverse=True)
    if len(taxa)<2:
        return False
    slots = np.zeros((len(taxa),len(taxa)),bool)
    np.logical_or.at(slots, rank.reshape(-1), ~occupied[np.ix_(genes,taxa)])
    np.fill_diagonal(slots,False)
    return bool((slots & slots.T).any())


@dataclass
class Plan:
    block: np.ndarray
    changed: np.ndarray
    whole: np.ndarray
    possible: np.ndarray
    need: np.ndarray
    fresh: np.ndarray


def prior(a, candidate, species):
    """No B root decisions, native pairs, reference or tree files are inputs."""
    n = len(species)
    check(a,species)
    block = partition(a.groups, a.candidate, candidate)
    total = int(block.max())+1
    def any_in_block(mask):
        return np.bincount(block[mask],minlength=total)>0
    different = fracture(a.candidate,candidate) | fracture(candidate,a.candidate)
    changed = any_in_block(different)
    whole = changed & ~any_in_block(fracture(a.groups,candidate))
    occupied = np.zeros((n,int(species.max())+1),bool)
    i,j = np.divmod(a.pairs,n)
    occupied[i,species[j]] = True
    occupied[j,species[i]] = True
    need = projected(candidate,species)
    possible = np.zeros(total,bool)
    for genes in components(candidate,whole[block]):
        h = block[genes[0]]
        if not possible[h] and mutually_open(genes,species,occupied):
            possible[h] = True
    # A bypassed B is single-copy or all one species. If every old
    # group is contained, it is impossible to add an occupied slot:
    # its unique partner in B must be the one already paired in A.
    return Plan(block,changed,whole,possible,need,need & different)


def scope(a, b, species, plan, active):
    """Hide all B decisions in excluded components; retain only A."""
    n = len(species)
    use = active[plan.block]
    labels = np.where(use,b.groups.astype(np.int64)+n,a.groups)
    merged = np.unique(labels,return_inverse=True)[1].reshape(-1)
    pairs = np.sort(np.r_[a.pairs[~use[a.pairs//n]],b.pairs[use[b.pairs//n]]])
    masked = Product(b.candidate,merged,pairs)
    return next(item[2:] for item in route(a,masked,species)
                if item[:2]==("candidate","vacant"))


def execute(a, b, species, plan):
    check(b,species)
    if fracture(b.groups,b.candidate).any():
        raise ValueError("Donor groups bridge candidates")
    plain, final = [scope(a,b,species,plan,allowed) for allowed in (plan.changed,plan.possible)]
    # Raw group indices are arbitrary. Match canonical classes, not row numbers.
    groups,pairs,note = final
    tags = ("group_sha","pair_sha","block_sha","accepted_sha","blocks_accepted","added")
    if (any(note[t]!=plain[2][t] for t in tags) or not np.array_equal(plain[1],pairs)
            or fracture(groups,plain[0]).any() or fracture(plain[0],groups).any()
            or fracture(a.groups,groups).any() or len(pairs)!=len(a.pairs)+note["added"]):
        raise ValueError("Pre-screen changed predictions")
    return groups,pairs,dict(blocks=len(plan.changed),changed=int(plan.changed.sum()),
            intact=int(plan.whole.sum()),possible=int(plan.possible.sum()),**{k:note[k] for k in tags})


def digraph_core(x, y, size):
    """Peel all vertices lacking an incoming OR outgoing witness."""
    core = np.zeros(size,bool)
    while len(x):
        eligible = (np.bincount(x,minlength=size)>0) & (np.bincount(y,minlength=size)>0)
        keep = eligible[x] & eligible[y]
        if keep.all():
            return eligible
        x,y = x[keep],y[keep]
    return core


def before_bridges(a, candidate, sp, primary, fresh):
    """Upper bound the tree set needed for R921 before donor tree inference."""
    n = len(sp)
    g = a.groups
    complete = fresh & ~fracture(g,candidate)
    out = []
    for start in range(0,len(primary[0]),1000000):
        x,y = (src[start:start+1000000] for src in primary[:2])
        keep = complete[x] & complete[y] & (candidate[x]==candidate[y]) & (g[x]!=g[y])
        out.append(g[x[keep]].astype(np.int64)*n + g[y[keep]])
    edges = np.unique(np.concatenate(out)) if out else np.empty(0,np.int64)
    x,y = np.divmod(edges,n)
    # Use several words for broad panels. Same-species copies in
    # different blocks cannot witness a nonoverlap speciation.
    words = np.zeros((int(sp.max())//64+1,n),np.uint64)
    np.bitwise_or.at(words,(sp//64,g),np.uint64(1) << (sp%64).astype(np.uint64))
    mask = np.ones(len(x),bool)
    for w in words:
        mask &= (w[x] & w[y])==0
    core = digraph_core(x[mask],y[mask],n)
    participating = core[g] & complete
    trees = np.bincount(candidate[participating],minlength=n)>0
    return trees[candidate],dict(edges=len(x),disjoint=int(mask.sum()),core=int(core.sum()),
                                graph_hash=fingerprint(edges[mask]))


def work(labels, lengths, keep, ceiling):
    if ((lengths<=0).any() or np.any(fracture(labels,keep.astype(int)))):
        raise ValueError("Incomplete or invalid workload")
    sizes = np.bincount(labels[keep])
    aa = np.bincount(labels[keep],weights=lengths[keep]).astype(np.int64)
    return dict(trees=int((sizes>0).sum()),genes=int(sizes.sum()),residues=int(aa.sum()),
                possible_pairs=int((sizes*(sizes-1)//2).sum()),largest=int(sizes.max(initial=0)),
                longest=int(aa.max(initial=0)),oversize=int((sizes>ceiling).sum()),
                oversize_residues=int(aa[sizes>ceiling].sum()))


def workloads(a, candidate, sp, lengths, plan, extra=()):
    original = projected(a.candidate,sp)
    top = np.bincount(a.candidate[original]).max(initial=0)
    yield dict(stage="anchor",**work(a.candidate,lengths,original,top))
    for key,mask in (("donor",plan.need),("additional",plan.fresh),
                     ("intact",plan.fresh & plan.whole[plan.block]),
                     ("screened",plan.fresh & plan.possible[plan.block]),*extra):
        yield dict(stage=key,**work(candidate,lengths,mask,top))
