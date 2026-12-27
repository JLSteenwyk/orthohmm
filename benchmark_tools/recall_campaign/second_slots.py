"""R839. Conditional capacity of direct hits without changing the HMM cutoff."""
from collections import deque
import os
import sys

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

import second_flows as s
from common import HERE, REC, digest, task_cpus, write
from report import table


def certify(graph, match):
    """Verify an injective assignment and a vertex cover of the same size."""
    n,m = graph.shape
    if match.shape!=(n,) or np.any((match < -1)|(match >= m)):
        raise ValueError("Invalid slot")
    selected, = np.where(match>=0)
    if (len(np.unique(match[selected]))!=len(selected)
            or (len(selected) and not np.all(graph[selected,match[selected]]))):
        raise ValueError("Repeated or unavailable slot")
    owner = np.full(m,-1,int)
    owner[match[selected]] = selected
    left = match<0
    queue = deque(np.flatnonzero(left))
    right = np.zeros(m,bool)
    while queue:
        i = queue.popleft()
        for j in graph.indices[graph.indptr[i]:graph.indptr[i+1]]:
            right[j] = True
            if owner[j]==-1:
                raise ValueError("Augmenting path found")
            if not left[owner[j]]:
                left[owner[j]] = True
                queue.append(owner[j])
    # Cover: unreachable requests plus reachable slots.
    u, v = graph.nonzero()
    if np.any(left[u]&~right[v]) or (~left).sum()+right.sum()!=len(selected):
        raise ValueError("Invalid cover")
    return dict(one_slot=len(selected),cover_pairs=int((~left).sum()),cover_slots=int(right.sum()))


def capacity(q,t,sp,a,b):
    """Each missed pair can consume one of at most two directed slots."""
    if not (q.shape==t.shape==a.shape==b.shape) or np.any(~(a|b)) or np.any(sp[q]==sp[t]):
        raise ValueError("No eligible direction")
    if not len(q):
        return dict(slots=0,two_way=0,one_slot=0,cover_pairs=0,cover_slots=0)
    # A direction consumes the query's single nomination in the other taxon.
    query = np.concatenate([q[a],t[b]]).astype(np.int64)
    other = np.concatenate([sp[t[a]],sp[q[b]]])
    raw = query*(int(sp.max())+1)+other
    slots, v = np.unique(raw,return_inverse=True)
    u = np.concatenate([np.flatnonzero(a),np.flatnonzero(b)])
    matrix = csr_matrix((np.ones(len(u),bool),(u,v)),shape=(len(q),len(slots)))
    match = maximum_bipartite_matching(matrix,perm_type="column")
    return dict(slots=len(slots),two_way=int((a&b).sum()),**certify(matrix,match))


def units(state,op,trace):
    ref = state.ref
    active = ref.positive
    if not ref.present.all():
        raise ValueError("Missing reference protein")
    q,t = ref.x[active],ref.y[active]
    direct,a,b = s.directed(trace,ref.n,q,t)
    fwd,rev = op.stage(q,t),op.stage(t,q)
    possible = s.availability(fwd,rev,a,b)
    miss = ref.eligible[active]&~state.tp[active]
    existing = miss&(direct|(np.maximum(fwd,rev)==6))
    neither = miss&~existing
    open_mask = neither&(possible==2)
    cross = ref.sp[q]!=ref.sp[t]
    if np.any(open_mask&~cross):
        raise ValueError("Unexpected direction")
    masks = dict(all_eligible=miss,existing=existing,all_open=open_mask,
                 all_members=neither&(((fwd>=2)&a)|((rev>=2)&b)),
                 plus_singletons=neither&(((fwd>=1)&a)|((rev>=1)&b)),
                 all_passing=neither&cross&(a|b))
    if ref.name in ("OrthoBench","SwissTrees"):
        unit, counts = ref.fi[active],state.counts
    else:
        unit = np.zeros(len(q),int)
        counts = state.counts.sum(axis=0,keepdims=True)
    for i,(tp,fp,fn) in enumerate(counts):
        in_unit = unit==i
        subset = in_unit&open_mask
        if (len(np.unique(ref.keys[active][subset]))!=subset.sum() or
                (tp+fp+fn)!=int(tp+fp+fn) or in_unit.sum()!=tp+fn):
            raise ValueError("Duplicated pair or inconsistent family")
        limit = capacity(q[subset],t[subset],ref.sp,((fwd>=3)&a)[subset],((rev>=3)&b)[subset])
        divisor = len(ref.groups[i])-1 if ref.name=="OrthoBench" else 1
        yield dict(index=i,tp=int(tp),fp=int(fp),fn=int(fn),divisor=divisor,**limit,
                   **{k:int((in_unit&v).sum()) for k,v in masks.items()})


def run(label):
    if task_cpus()!=1:
        raise ValueError("Single evaluator")
    _,ds = label.split("-")
    dest = REC/"results"/label
    dest.mkdir()
    folder,receipt,stamp = s.design.verified("R832",ds)
    if receipt["script"]!=digest(s.design.__file__):
        raise ValueError("Different nomination design")
    d = s.cli.Dataset(ds)
    groups = np.load(s.design.artifact("R001",ds,"seq.npy"))
    with np.load(folder/"matrix.npz") as z:
        op = s.Opportunities(d.sp,groups,z["genes"],z["choice"],z["accepted"])
    trace = dict(np.load(s.design.artifact("R003",ds,"trace.npz")))
    out = []
    for mode,key in zip(("seq","phy"),s.cli.OUR,strict=True):
        for arm,ep,state,source in s.cli.ours(d,key):
            if arm!="recovery":
                continue
            s.checked(state.ref,key,arm,source,state)
            data = list(units(state,op,trace))
            out.extend(dict(mode=mode,endpoint=ep,**r) for r in data)
            print(mode,ep,sum(x["one_slot"] for x in data),sum(x["all_open"] for x in data),flush=True)
    table(dest/"units.tsv",out)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=ds,script=digest(__file__),
          design=stamp,flow=digest(s.__file__),calls=digest(HERE/"R668_scores.tsv"),
          files={"units.tsv":digest(dest/"units.tsv")}))


if __name__=="__main__":
    run(sys.argv[1])
