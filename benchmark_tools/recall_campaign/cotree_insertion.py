"""R590. Maximum-cardinality supported cograph insertion into a small host.

Each neighborhood is a nonnegative Python bitset in local stable gene order.
Substitution of a second cograph for the inserted vertex is valid as long as
the entire guest takes this same neighborhood. No unsupported edges are added.
"""
from dataclasses import dataclass


def bits(mask):
    if mask<0:
        raise ValueError("Negative mask")
    while mask:
        head = mask & -mask
        yield head.bit_length()-1
        mask ^= head


def _split(adj, node, invert):
    """Connected components of an induced subgraph or its complement."""
    unseen = node
    while unseen:
        frontier = unseen & -unseen
        visited = 0
        while frontier:
            visited |= frontier
            unseen &= ~frontier
            more = 0
            for v in bits(frontier):
                more |= ~adj[v] if invert else adj[v]
            frontier = more & unseen
        yield visited


@dataclass(frozen=True)
class Cotree:
    members: int
    join: bool
    children: tuple

    def select(self, eligible):
        if eligible<0 or eligible & ~self.members:
            raise ValueError("Neighborhood outside host")
        return self._best(eligible)

    def _best(self, eligible):
        actual = eligible & self.members
        if not actual or actual == self.members:
            return actual
        whole = 0
        gaps = []
        for child in self.children:
            if child.members & eligible == child.members:
                whole |= child.members
            else:
                gaps.append(child)
        if self.join:
            # In the complement all untouched vertices must be whole children
            # or lie in just one partial child.
            if len(gaps)==1:
                whole |= gaps[0]._best(eligible)
            return whole
        # In a union one partial child excludes every other child.
        choices = [whole]
        choices.extend(c._best(eligible) for c in gaps if c.members & eligible)
        return max(choices, key=lambda v:(v.bit_count(), -v))


def decompose(adj):
    """Reject hosts that are not simple undirected cographs."""
    n = len(adj)
    if not n:
        raise ValueError("Empty host")
    rows = tuple(int(x) for x in adj)
    for i,neighbors in enumerate(rows):
        if neighbors<0 or neighbors>>n or neighbors & (1<<i):
            raise ValueError("Invalid adjacency")
        if any(not rows[j] & (1<<i) for j in bits(neighbors)):
            raise ValueError("Asymmetric adjacency")

    def visit(node):
        if not node & (node-1):
            return Cotree(node,False,())
        split = tuple(_split(rows,node,False))
        joined = len(split)==1
        if joined:
            split = tuple(_split(rows,node,True))
            if len(split)==1:
                raise ValueError("Contains an induced P4")
        return Cotree(node,joined,tuple(visit(x) for x in split))

    return visit((1<<n)-1)
