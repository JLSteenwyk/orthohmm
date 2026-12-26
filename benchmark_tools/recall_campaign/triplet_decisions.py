"""R552. Phy native relation only: test compatible edits beneath a union node."""
from itertools import product
import os
import sys
import time

import numpy as np
from numba import njit

import triplet_capacity as capacity
from common import REC, digest, read, write, timed
from context_score import hit_count
from reference import Dataset, contains
from report import table
from scores import group_stats
from screen_combine import cache
from screen_inparalogs import addition
from screen_islands import controls
from species_triplets import partition


@njit(cache=True)
def cograph(adj):
    stack = [np.arange(len(adj),dtype=np.int64)]
    while stack:
        vs = stack.pop()
        if len(vs) < 4:
            continue
        comp, length = partition(adj,vs,False)
        if length == 1:
            comp,length = partition(adj,vs,True)
            if length == 1:
                return False
        for k in range(length):
            child = vs[comp[vs]==k]
            if len(child) >= 4:
                stack.append(child)
    return True


@njit(cache=True)
def verify_changed(order, off, pos, old, starts, new, newstarts):
    n = len(order)
    roots = 0
    for g in range(len(off)-1):
        m = off[g+1]-off[g]
        for i in range(off[g],off[g+1]):
            a = order[i]
            if newstarts[a+1] != newstarts[a]:
                break
        else:
            continue
        roots += 1
        if m < 4:
            continue
        adj = np.full((m,m),-1,np.int8)
        for i in range(off[g],off[g+1]):
            a = order[i]
            u = pos[a]
            for k in range(starts[a],starts[a+1]):
                v = pos[old[k]%n]
                adj[u,v] = adj[v,u] = 1
            for k in range(newstarts[a],newstarts[a+1]):
                v = pos[new[k]%n]
                adj[u,v] = adj[v,u] = 1
        if not cograph(adj):
            raise ValueError("Edits introduce a P4")
    return roots


class Verify:
    """Unchanged roots have the R548 certificate. Recheck every affected root."""
    def __init__(self, old, sp):
        self.g, self.pairs, self.sp = old["groups"],old["keys"],sp
        n = len(self.g)
        self.order = np.argsort(self.g,kind="stable")
        self.off = np.r_[0,np.bincount(self.g).cumsum()]
        self.pos = np.empty(n,np.int64)
        self.pos[self.order] = np.arange(n)-self.off[self.g[self.order]]
        self.starts = np.r_[0,np.bincount(self.pairs//n,minlength=n).cumsum()]

    def check(self, keys):
        a,b = np.divmod(keys,len(self.g))
        if (np.any(a >= b) or np.any(a<0) or np.any(np.diff(keys)<=0)
                or np.any(self.g[a]!=self.g[b]) or np.any(self.sp[a]==self.sp[b])
                or np.any(contains(self.pairs,keys))):
            raise ValueError("Not new, unique cross-species pairs in the same root")
        starts = np.r_[0,np.bincount(a,minlength=len(self.g)).cumsum()]
        affected = verify_changed(self.order,self.off,self.pos,self.pairs,self.starts,keys,starts)
        if affected != len(np.unique(self.g[a])):
            raise ValueError("Missing edited root")
        return affected


@njit(cache=True)
def pick(order, a, b, n):
    used = np.zeros(2*n,np.bool_)
    result = np.zeros(len(a),np.bool_)
    for i in order:
        if not used[a[i]] and not used[b[i]]:
            result[i] = True
            used[a[i]] = used[b[i]] = True
    return result


def matching(a,b,support,size,first,n,greedy):
    ids = np.flatnonzero(support > 0)
    if not greedy:
        count = np.bincount(np.r_[a[ids],b[ids]],minlength=2*n)
        return (support>0) & (count[a]==1) & (count[b]==1)
    # Sensitivity only. Fraction of proposed edges witnessed, then number
    # of witnesses (edges, not adjacent copies), finally stable gene order.
    order = np.lexsort((first[ids],-support[ids],-support[ids]/size[ids]))
    return pick(ids[order],a,b,n)


def candidates(data,n,leaders):
    for whole in (True,False):
        eligible = data[:,3 if whole else 4] == 1
        mat = data[eligible]
        pair = capacity.groups(mat,n)
        if whole:
            codes, first, ix, size = np.unique(pair,return_index=True,return_inverse=True,return_counts=True)
        else:
            codes = pair
            first = ix = np.arange(len(pair))
            size = np.ones_like(pair)
        a,b = np.divmod(codes,2*n)
        leader = leaders[eligible]
        taxa = mat[:,10]+mat[:,11]
        for t,h,greedy in product(range(3),range(3),(False,True)):
            wall,cpu = time.monotonic(),time.process_time()
            support = np.bincount(ix[(taxa>=t) & (leader>=h)],minlength=len(a))
            active = matching(a,b,support,size,mat[first,0],n,greedy)
            take = active[ix]
            keys = mat[take,0].copy()
            if len(keys) != size[active].sum():
                raise ValueError("Incomplete cross-links")
            name = ".".join(("join" if whole else "one",f"taxa{t}",f"hmm{h}",
                             "greedy" if greedy else "unique"))
            report = dict(proposed=int(np.count_nonzero(support)),edits=int(active.sum()),
                          conflicts=int(np.count_nonzero(taxa[take])),
                          leaders=int(np.count_nonzero(leader[take])),
                          wall_s=time.monotonic()-wall,cpu_s=time.process_time()-cpu)
            yield name,keys,report


def run(ds,dest):
    if ds != "qfo":
        raise ValueError("Only QfO evaluates native pairs")
    dest.mkdir()
    clock = {}
    with timed(clock,"control"):
        src = REC/f"results/R551-{ds}"
        manifest = read(src/"verified.json")
        if (manifest["code"] != digest(capacity.__file__)
                or manifest["source"] != digest(REC/f"results/R550-{ds}/verified.json")
                or any(digest(src/k)!=v for k,v in manifest["files"].items())):
            raise ValueError("Capacity source changed")
        d = Dataset(ds)
        old,data,base = capacity.verified(d)
        check = Verify(old,d.sp)
        stats = group_stats(old["groups"],d.sp)
        control = controls(d)[-1]["phy"]
    with timed(clock,"evidence"):
        mat = data["missing"]
        mat = mat[(mat[:,3] | mat[:,4]) > 0]
        x,y = np.divmod(mat[:,0],d.n)
        leader = hit_count(x,y,cache(d,"R201","prior"),d.n)
    out = []
    with timed(clock,"pair_decisions"):
        for arm,keys,metrics in candidates(mat,d.n,leader):
            roots = check.check(keys)
            for r,prior in zip(d.refs,control):
                before = base[r.name]
                after = addition(r,before,keys)
                diff = after.change(before)
                if diff["lost_tp"] or diff["removed_fp"]:
                    raise ValueError("Dropped calls")
                out.append(dict(experiment=arm,mode="phy",endpoint=r.name,**after.summary,
                                **after.change(prior),**stats,native=len(old["keys"])+len(keys),
                                extra_pairs=len(keys),affected_roots=roots,**metrics,
                                **{"vs_selected_"+k:v for k,v in diff.items()}))
            print(arm,len(keys),roots,flush=True)
        table(dest/"scores.tsv",out)
    write(dest/"verified.json",dict(dataset=ds,job=os.environ["SLURM_JOB_ID"],clock=clock,
          code=digest(__file__),source=digest(src/"verified.json"),
          leaders=digest(REC/f"results/R201-{ds}/prior.npz"),
          files={"scores.tsv":digest(dest/"scores.tsv")}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
