"""Discrete retained-lineage model: marginal speciation over all placements of the gene root."""
from dataclasses import dataclass
import math

import numpy as np
from numba import njit


TURNOVER = ((.02, .10), (.15, .35))


@dataclass(frozen=True)
class Plan:
    order: np.ndarray       # children indices, -1 for terminal observation
    observed: np.ndarray    # guide leaf per terminal observation
    guide: np.ndarray       # binary species tree in postorder
    start: int              # first stem shared by all represented taxa
    edges: np.ndarray       # directed messages at the two ends of each undirected edge
    node: np.ndarray        # vertex emitting each directed message
    paths: np.ndarray       # (next vertex, undirected edge) for each neighbor
    leaves: int


def build(guide, tip_species, links):
    """Visit both sides of every edge once, followed by the candidate root joins.

    Gene tips must be numbered 0..k-1, with distinct internal vertex indices >= k.
    The guide may contain unsampled taxa. Species IDs are node indices in guide.
    """
    for raw in (guide, tip_species, links):
        if not np.issubdtype(np.asarray(raw).dtype, np.integer):
            raise ValueError("Integer indices required")
    guide = np.asarray(guide, np.int64)
    tips = np.asarray(tip_species, np.int64)
    if (guide.ndim != 2 or guide.shape[1] != 2 or tips.ndim != 1 or len(tips) < 2
            or np.any(tips < 0) or np.any(tips >= len(guide)) or np.any(guide[tips] != -1)):
        raise ValueError("Invalid leaf assignment")
    if (np.any(guide < -1) or np.any(guide >= np.arange(len(guide))[:, None])
            or np.any((guide[:, 0] < 0) != (guide[:, 1] < 0))
            or not np.array_equal(np.sort(guide[guide >= 0]), np.arange(len(guide)-1))):
        raise ValueError("Expected a postorder binary species tree")
    counts = np.bincount(tips, minlength=len(guide))
    for i, (x, y) in enumerate(guide):
        if x >= 0:
            counts[i] = counts[x] + counts[y]
    start = int(np.flatnonzero(counts == len(tips))[0])

    n = 2*len(tips) - 2
    adj = [[] for _ in range(n)]
    links = np.asarray(links, np.int64)
    if links.shape != (n-1, 2) or np.any(links < 0) or np.any(links >= n):
        raise ValueError("Wrong size gene tree")
    for u, v in links.tolist():
        adj[u].append(v)
        adj[v].append(u)
    if any(len(d) != (1 if i < len(tips) else 3) for i, d in enumerate(adj)):
        raise ValueError("Expected unrooted binary topology")
    visit = [0]
    up = {0: -1}
    for u in visit:
        for v in adj[u]:
            if v == up[u]:
                continue
            if v in up:
                raise ValueError("Cycle in tree")
            up[v] = u
            visit.append(v)
    if len(visit) != n:
        raise ValueError("Disconnected gene tree")
    arcs = [(u, up[u]) for u in visit[1:][::-1]] + [(up[u], u) for u in visit[1:]]
    mid = {a: i for i, a in enumerate(arcs)}
    obs = np.full(3*(n-1), -1, np.int64)
    order = np.full((len(obs), 2), -1, np.int64)
    for i, (u, v) in enumerate(arcs):
        if u < len(tips):
            obs[i] = tips[u]
        else:
            order[i] = [mid[k, u] for k in adj[u] if k != v]
    edges = np.array([(mid[u,v], mid[v,u]) for u,v in links.tolist()], np.int64)
    order[len(arcs):] = edges
    if np.any(order >= np.arange(len(obs))[:, None]):
        raise ValueError("Message schedule is not topological")
    paths = np.full((n, 3, 2), -1, np.int64)
    idx = {a: i for i, (u,v) in enumerate(links.tolist()) for a in ((u,v), (v,u))}
    for u, neighbors in enumerate(adj):
        for j, v in enumerate(neighbors):
            paths[u, j] = v, idx[u,v]
    return Plan(order, obs, guide, start, edges, np.array([u for u,v in arcs]), paths, len(tips))


@njit(cache=True)
def logplus(x, y):
    if x < y:
        x, y = y, x
    if y == -np.inf:
        return x
    return x + math.log1p(math.exp(y-x))


@njit(cache=True)
def events(schedule, observed, guide, start, nev, dup, loss):
    """Inside pass in log space and outside pass using normalized transition weights."""
    terminal = math.log(1.-dup)
    duplicate = math.log(2.*dup)  # the two retained products are exchangeable
    split = math.log((1.-dup)*(1.-loss)/(1.+loss))
    single = math.log((1.-dup)*loss/(1.+loss))
    inside = np.full((len(schedule), len(guide)), -np.inf)
    for k in range(len(schedule)):
        a, b = schedule[k]
        for s in range(start+1):
            x, y = guide[s]
            cost = terminal if s == observed[k] else -np.inf
            if a >= 0:
                cost = duplicate + inside[a,s] + inside[b,s]
                if x >= 0:
                    cost = logplus(cost, split + inside[a,x] + inside[b,y])
                    cost = logplus(cost, split + inside[a,y] + inside[b,x])
            if x >= 0:
                cost = logplus(cost, single + logplus(inside[k,x], inside[k,y]))
            inside[k,s] = cost

    # Root placements carry equal prior weight. Normalization constants
    # common to all labeled reconciliations cancel from the marginals.
    normal = -np.inf
    first = len(schedule)-nev
    for k in range(first, len(schedule)):
        normal = logplus(normal, inside[k,start])
    reach = np.zeros_like(inside)
    for k in range(first, len(schedule)):
        reach[k,start] = math.exp(inside[k,start]-normal)
    speciation = np.zeros(len(schedule))
    mass = np.zeros(len(schedule))
    for k in range(len(schedule)-1, -1, -1):
        a, b = schedule[k]
        for s in range(start, -1, -1):
            if reach[k,s] == 0.:
                continue
            x, y = guide[s]
            f, r = inside[k,s], reach[k,s]
            if x >= 0:
                reach[k,x] += r * math.exp(single + inside[k,x]-f)
                reach[k,y] += r * math.exp(single + inside[k,y]-f)
            if a < 0:
                if s == observed[k]:
                    mass[k] += r
                continue
            weight = r * math.exp(duplicate + inside[a,s] + inside[b,s]-f)
            reach[a,s] += weight
            reach[b,s] += weight
            mass[k] += weight
            if x >= 0:
                left = r * math.exp(split + inside[a,x] + inside[b,y]-f)
                right = r * math.exp(split + inside[a,y] + inside[b,x]-f)
                reach[a,x] += left
                reach[b,y] += left
                reach[a,y] += right
                reach[b,x] += right
                speciation[k] += left + right
                mass[k] += left + right
    return normal, mass, speciation


@njit(cache=True)
def pair_sum(edge, node, paths, leaves, values):
    """Sum MRCA event masses for all tip pairs in O(number of tips squared).

    At a degree-three node the weight of crossing branches i,j is the
    mass for the *remaining* parent orientation k. Allocate half the
    total minus w_i to half-edge i, so h_i + h_j = w_k. Each edge-root
    event contributes directly to the edge on which that root lies.
    """
    total = np.zeros(len(paths))
    for i, u in enumerate(node):
        total[u] += values[i]
    length = values[len(node):].copy()
    for t in range(len(edge)):
        for i in edge[t]:
            u = node[i]
            if u >= leaves:
                length[t] += total[u]*.5-values[i]
    out = np.zeros((leaves, leaves))
    prev = np.empty(len(paths), np.int64)
    dist = np.empty(len(paths))
    stack = np.empty(len(paths), np.int64)
    for p in range(leaves):
        stack[0] = p
        prev[p] = -1
        dist[p] = 0.
        size = 1
        while size:
            size -= 1
            u = stack[size]
            for j in range(3):
                v, k = paths[u,j]
                if v < 0 or v == prev[u]:
                    continue
                dist[v] = dist[u] + length[k]
                if v < leaves:
                    out[p,v] = dist[v]
                else:
                    prev[v] = u
                    stack[size] = v
                    size += 1
    return out


def marginal(plan, dup, loss):
    if not (0 < dup < .5 and 0 < loss < 1):
        raise ValueError("Invalid conditional model parameters")
    p = plan
    normal, mass, spec = events(p.order,p.observed,p.guide,p.start,len(p.edges),dup,loss)
    vertex = np.bincount(p.node, weights=mass[:len(p.node)])
    edge = mass[len(p.node):]
    err = max(abs(edge.sum()-1.), np.max(np.abs(vertex-1.)))
    if not np.isfinite(normal) or not err < 1e-8:
        raise ValueError("Unnormalized root or vertex")
    all_event = pair_sum(p.edges,p.node,p.paths,p.leaves,mass)
    np.fill_diagonal(all_event, 1.)
    if not np.max(np.abs(all_event-1.)) < 1e-8:
        raise ValueError("Unnormalized MRCA")
    out = pair_sum(p.edges,p.node,p.paths,p.leaves,spec)
    if (np.any(~np.isfinite(out)) or out.min() < -1e-8 or out.max() > 1+1e-8
            or not np.max(np.abs(out-out.T)) < 1e-8):
        raise ValueError("Invalid speciation mass")
    tip = np.empty(p.leaves, np.int64)
    tip[p.node[p.node < p.leaves]] = p.observed[:len(p.node)][p.node < p.leaves]
    if np.max(np.abs(out[tip[:,None] == tip[None,:]])) > 1e-8:
        raise ValueError("Co-specific orthology")
    out = np.clip((out+out.T)/2., 0., 1.)
    out[tip[:,None] == tip[None,:]] = 0.
    return out, edge, normal
