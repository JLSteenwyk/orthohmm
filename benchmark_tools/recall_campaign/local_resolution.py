"""Small exact duplication-loss subproblems with ties retained, not broken by leaf order."""
from functools import lru_cache
from itertools import combinations
from typing import NamedTuple


class State(NamedTuple):
    species: int             # Bitset of descendant species
    node: int                # Position in species guide
    ever: bool = False       # Some optimum contains a root duplication
    always: bool = False
    cost: int = 0
    ways: int = 1
    allowed: int = 0         # Cross-block pair bits from at least one optimum
    certain: int = 0         # Cross-block pair bits from every optimum
    strict: int = 0          # Also requires LCA consistency in every optimum

    def child(self):
        # Pairs internal to a boundary subtree have already been recorded.
        return State(self.species,self.node,self.ever,self.always)


def code(i,j):
    return 1 << (max(i,j)*(max(i,j)-1)//2 + min(i,j))


@lru_cache(maxsize=256)
def splits(mask):
    """Unordered, nonempty bipartitions; fix the first child on one side."""
    found = []
    i = (mask-1)&mask
    while i:
        j = mask ^ i
        if i>j:
            across = 0
            for a in range(mask.bit_length()):
                if i&(1<<a):
                    for b in range(mask.bit_length()):
                        if j&(1<<b):
                            across |= code(a,b)
            found.append((i,j,across))
        i = (i-1)&mask
    return found


def merge(a,b,bits,lca,depth,penalty):
    parent = int(lca[a.node,b.node])
    duplicate = parent==a.node or parent==b.node
    losses = depth[a.node]+depth[b.node]-2*depth[parent] - (0 if duplicate else 2)
    if losses<0:
        raise ValueError("Guide depth inconsistent with ancestry")
    cost = a.cost + b.cost + losses + penalty*duplicate
    overlap = bool(a.species & b.species)
    root_dup = overlap and parent==len(lca)-1
    ever = root_dup or a.ever or b.ever
    always = root_dup or a.always or b.always
    return State(a.species|b.species,parent,ever,always,cost,a.ways*b.ways,
                 a.allowed|b.allowed|(bits if not overlap and not always else 0),
                 a.certain|b.certain|(bits if not overlap and not ever else 0),
                 a.strict|b.strict|(bits if not duplicate and not overlap and not ever else 0))


def best(a,b):
    if a is None or b.cost<a.cost:
        return b
    if a.cost<b.cost:
        return a
    if a.node!=b.node or a.species!=b.species:
        raise ValueError("Different guide subproblems")
    return State(a.species,a.node,a.ever or b.ever,a.always and b.always,a.cost,
                 a.ways+b.ways,a.allowed|b.allowed,a.certain&b.certain,a.strict&b.strict)


def optimum(children,lca,depth,penalty):
    n = len(children)
    if not 2<=n<=7:
        raise ValueError("Unbounded or unary component")
    dp = {1<<i:s.child() for i,s in enumerate(children)}
    for mask in range(1,1<<n):
        if mask in dp:
            continue
        choice = None
        for i,j,across in splits(mask):
            choice = best(choice,merge(dp[i],dp[j],across,lca,depth,penalty))
        dp[mask] = choice
    return dp[(1<<n)-1]


def fixed(children,lca):
    """Original positive-paralogy event, including intact native multifurcations."""
    occupied = 0
    parent = children[0].node
    overlap = False
    for s in children:
        overlap = overlap or bool(s.species & occupied)
        occupied |= s.species
        parent = int(lca[s.node,parent])
    root_dup = overlap and parent==len(lca)-1
    ever = root_dup or any(s.ever for s in children)
    always = root_dup or any(s.always for s in children)
    consistent = not any(s.node==parent for s in children)
    bits = (1<<(len(children)*(len(children)-1)//2))-1
    return State(occupied,parent,ever,always,0,1,bits if not overlap and not always else 0,
                 bits if not overlap and not ever else 0,
                 bits if consistent and not overlap and not ever else 0)


def blocks(tree,threshold,limit=7):
    # Collapse measured weak edges, but keep the chosen root split. If
    # a connected region is too large, retain all its original edges.
    weak = {v for v in tree.preorder_node_iter() if not v.is_leaf() and
            v.parent_node is not None and v.parent_node is not tree.seed_node and
            v.label is not None and 0<=float(v.label)<threshold}
    blocks,skipped = {},0
    for node in tree.preorder_node_iter():
        if node in weak or node.is_leaf():
            continue
        pending = node.child_nodes()
        boundary,internal = [],[]
        while pending:
            v = pending.pop()
            if v in weak:
                internal.append(v)
                pending.extend(v.child_nodes())
            else:
                boundary.append(v)
        if not internal:
            blocks[node] = node.child_nodes(),False
        elif len(boundary)>limit:
            skipped += 1
            for v in [node,*internal]:
                blocks[v] = v.child_nodes(),False
        else:
            blocks[node] = boundary,True
    return blocks,len(weak),skipped


def reconcile(tree,ids,sp,lca,depth,threshold,penalty):
    """Return triples (gene indices, existential/universal/strict pair bit flags)."""
    blocks_,weak,skipped = blocks(tree,threshold)
    info = dict(weak=weak,skipped=skipped,solved=0,multiple=0,cost=0)
    states = {}
    calls = []
    for v in tree.postorder_node_iter():
        if v.is_leaf():
            gene = ids[v.taxon.label]
            s = int(sp[gene])
            states[v] = [gene],State(1<<s,s)
            continue
        if v not in blocks_:
            continue
        children,solve = blocks_[v]
        genes,old = zip(*(states.pop(c) for c in children),strict=True)
        if solve:
            result = optimum(old,lca,depth,penalty)
            info["solved"] += 1
            info["multiple"] += int(result.ways>1)
            info["cost"] += result.cost
        else:
            result = fixed(old,lca)
        if result.strict&~result.certain or result.certain&~result.allowed:
            raise ValueError("Impossible optimum")
        if result.allowed:
            for i,j in combinations(range(len(children)),2):
                bit = code(i,j)
                if result.allowed&bit:
                    flags = 1 + 2*bool(result.certain&bit) + 4*bool(result.strict&bit)
                    calls.append((genes[i],genes[j],flags))
        states[v] = [g for block in genes for g in block],result.child()
    if list(states)!=[tree.seed_node] or sorted(states[tree.seed_node][0])!=sorted(ids.values()):
        raise ValueError("Different leaf set")
    return calls,info
