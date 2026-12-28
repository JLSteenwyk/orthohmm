"""J007. Keep whole HMM sources and roots together when proposing edits."""
from dataclasses import dataclass

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

from witness_graph import LIMIT, _links, blocks


def components(u,v,n):
    matrix = csr_matrix((np.ones(len(u),np.bool_),(u,v)),shape=(n,n))
    return connected_components(matrix,directed=False)[1]


def compact(a):
    return np.unique(a,return_inverse=True)[1].astype(np.int32)


def intact(group,source):
    # The bipartite union of input trees and the inferred final partition.
    _,source = np.unique(source,return_inverse=True)
    n = group.max()+1
    labels = components(group,n+source,n+source.max()+1)
    return compact(labels[group])


def members(labels):
    sizes = np.bincount(labels)
    start = np.r_[0,sizes.cumsum()]
    order = np.argsort(labels,kind="stable")
    return [order[u:v] for u,v in zip(start,start[1:])]


def eligible(sets,sp):
    return np.array([2<=len(row)<=LIMIT and (sp[row]!=sp[row[0]]).any()
                     for row in sets],np.bool_)


@dataclass
class Scopes:
    local: np.ndarray
    wide: np.ndarray
    local_ok: np.ndarray
    wide_ok: np.ndarray
    links: int
    overflow: int

    def choose(self,scope):
        if scope=="base":
            return self.local,self.local_ok
        if scope=="linked":
            return self.wide,self.wide_ok
        raise ValueError("Unregistered scope")

    def pairs(self,sp):
        sets = members(self.wide)
        valid = [(i,i) for i in range(len(sets)) if self.wide_ok[i]]
        return blocks(sets,valid,sp)


def make(obs):
    sp = obs.graph.species
    local = intact(obs.group,obs.source)
    sizes = np.bincount(local)
    n = len(sizes)
    links = np.unique(_links(obs.graph,local,sizes,obs.lengths))
    a,b = divmod(links,n)
    broad = components(a,b,n)[local]
    big = np.bincount(broad)>LIMIT
    wide = compact(np.where(big[broad],n+local,broad))
    local_ok = eligible(members(local),sp)
    wide_ok = eligible(members(wide),sp)
    if np.any(local_ok[local]&~wide_ok[wide]):
        raise ValueError("Expansion lost a smaller eligible block")
    return Scopes(local,wide,local_ok,wide_ok,len(links),int(big.sum()))


def counts(z):
    return dict(blocks=len(z.local_ok),eligible=int(z.local_ok.sum()),
                genes_eligible=int(z.local_ok[z.local].sum()),links=z.links,
                large_components=z.overflow,linked_blocks=len(z.wide_ok),
                linked_eligible=int(z.wide_ok.sum()),linked_genes=int(z.wide_ok[z.wide].sum()))
