"""R597. Nominate unobserved X-Y hits via X-Z-Y, then score both directions by HMM."""
import os
import sys

import numpy as np
import orthohmm.orthohmm
import leidenalg._c_leiden
from numba import njit

import verify_spaces as vs
import relay_capacity as rc
from common import REC, digest, read, task_cpus, timed, write
from report import table


@njit(cache=True)
def restricted(sp, off, col, w):
    # CSR has increasing gene IDs. Retain at most two neighbors per species
    # then sort (decreasing weight, increasing gene index) within each row.
    taxa = sp.max()+1
    slots = np.full((taxa,2),-1,np.int32)
    order = np.empty(taxa*2,np.int32)
    out = np.empty(len(w),np.int32)
    starts = np.zeros(len(sp)+1,np.int64)
    for x in range(len(sp)):
        slots.fill(-1)
        for j in range(off[x],off[x+1]):
            t = sp[col[j]]
            a,b = slots[t]
            if a<0 or w[j]>w[a]:
                slots[t,1] = a
                slots[t,0] = j
            elif b<0 or w[j]>w[b]:
                slots[t,1] = j
        n = 0
        for t in range(taxa):
            for k in range(2):
                j = slots[t,k]
                if j<0:
                    break
                i = n
                while i>0:
                    a = order[i-1]
                    if w[a]>w[j] or (w[a]==w[j] and col[a]<col[j]):
                        break
                    order[i] = a
                    i-=1
                order[i] = j
                n+=1
        starts[x+1] = starts[x]+n
        out[starts[x]:starts[x+1]] = order[:n]
    return starts,out[:starts[-1]]


@njit(cache=True)
def propose(sp,off,col,w,starts,order,witnesses,limit):
    n,taxa = len(sp),sp.max()+1
    first = np.full(n,-1,np.int32)
    total = np.zeros(n)
    peak = np.zeros(n)
    touched = np.empty(2*taxa*witnesses,np.int32)
    best = np.empty(taxa,np.int32)
    merit = np.empty(taxa)
    selected = np.full((n,limit),-1,np.int32)
    for x in range(n):
        best.fill(-1)
        merit.fill(0.)
        for j in range(off[x],off[x+1]):
            first[col[j]] = x
        count = 0
        for i in range(starts[x],min(starts[x+1],starts[x]+witnesses)):
            a = order[i]
            z = col[a]
            for j in range(starts[z],starts[z+1]):
                b = order[j]
                y = col[b]
                if sp[x]==sp[y] or first[y]==x:
                    continue
                s = min(w[a],w[b])
                if total[y]==0.:
                    touched[count] = y
                    count+=1
                total[y]+=s
                peak[y] = max(peak[y],s)
        for k in range(count):
            y = touched[k]
            t = sp[y]
            s = peak[y]+0.25*total[y]
            if s>merit[t] or (s==merit[t] and y<best[t]):
                best[t],merit[t] = y,s
            total[y],peak[y] = 0.,0.
        for k in range(limit):
            winner = -1
            for t in range(taxa):
                if best[t]>=0 and (winner<0 or merit[t]>merit[winner] or
                                   (merit[t]==merit[winner] and best[t]<best[winner])):
                    winner = t
            if winner<0:
                break
            selected[x,k] = best[winner]
            best[winner] = -1
    return selected


def nominations(sp,csr,witnesses=24,limit=8):
    if (not len(sp) or min(witnesses,limit)<1 or sp.min()<0 or
        csr.shape!=(len(sp),len(sp)) or not csr.has_canonical_format or
        csr.nnz>=2**31 or len(sp)>=2**31 or (csr.data<=0).any() or
        not np.isfinite(csr.data).all()):
        raise ValueError("Invalid relay inputs")
    args = (sp,csr.indptr,csr.indices,csr.data)
    starts,order = restricted(*args)
    selected = propose(*args,starts,order,witnesses,limit)
    x,k = np.nonzero(selected>=0)
    y = selected[x,k]
    if np.any(sp[x]==sp[y]) or csr[x,y].sum()!=0:
        raise ValueError("Unexpected direct link or within-taxon nomination")
    return x.astype(np.int32),y,k.astype(np.int8)+1


def unique(n,x,y,rank):
    # Keep both proposals even if one side did not rank the other.
    a,b = np.minimum(x,y),np.maximum(x,y)
    keys,loc = np.unique(a.astype(np.int64)*n+b,return_inverse=True)
    ranks = np.zeros((len(keys),2),np.int8)
    ranks[loc,(x>y).astype(np.int8)] = rank
    if np.count_nonzero(ranks)!=len(rank) or (a==b).any():
        raise ValueError("Repeated or self nomination")
    return keys,ranks


def run(name,dest):
    vs.validate()
    if not vs.engine.is_c_available():
        raise ValueError("Require production HMM kernel")
    dest.mkdir()
    cpu = task_cpus()
    clock = {}
    with timed(clock,"input"):
        chk,db,sp,_ = vs.prepare(name)
        pin = digest(chk/"manifest.json")
        if pin!=read(REC/f"results/R003-{name}/verified.json")["checkpoint"]:
            raise ValueError("Changed dataset")
        hits = [np.load(chk/f"hit_{v}.npy",mmap_mode="r") for v in ("queries","targets","scores")]
        n = len(sp)
    with timed(clock,"graph"):
        csr = rc.graph(*hits,n)
    with timed(clock,"nominate"):
        x,y,r = nominations(sp,csr)
        keys,ranks = unique(n,x,y,r)
        print("proposed",len(r),"unique",len(keys),flush=True)
        del csr,hits
    with timed(clock,"score"):
        e = vs.rescore(db,sp,keys,cpu)
        sig = e["evalue"]<1e-4
        if len(sig)!=len(keys)*2 or len(sig)>16*n:
            raise ValueError("Unexpected workload")
    with timed(clock,"check"):
        prior,stamp = rc.prior("R053",name)
        with np.load(prior/"novel.npz") as prev:
            overlap = vs.verify_overlap(n,e,prev)
        if not sig[overlap].all():
            raise ValueError("Unexpected loss of significance")
        old = np.zeros(len(sig),bool)
        old[overlap] = True
        np.savez_compressed(dest/"rescored.npz",**e,old=old,undirected=keys,ranks=ranks)
        row = dict(genes=n,proposals=len(x),unique=len(keys),mutual=len(x)-len(keys),
                   scored=len(sig),passing=int(sig.sum()),novel=int((sig&~old).sum()),
                   targeted=len(overlap),top1=int(np.sum(r==1)))
        table(dest/"census.tsv",[row])
        print(row,flush=True)
    vs.validate()
    write(dest/"verified.json",dict(dataset=name,job=os.environ["SLURM_JOB_ID"],clock=clock,
           cpus=cpu,primary=pin,secondary=stamp,code=digest(__file__),graph=digest(rc.__file__),
           scorer=digest(vs.__file__),kernel=digest(vs.engine.__file__),
           files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
