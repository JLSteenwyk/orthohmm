"""R228. Competing consensus nominations. No pair labels in the index or rank."""
import os
import sys

import numpy as np
from numba import njit,prange,get_num_threads,get_thread_id

import profile_bank as bank
from orthohmm.search import prefilter
from common import REC,timed,digest,write,task_cpus
from report import table

WORDS=((0,1,2,3,4,5,6),(0,1,3,5,7,8))
CAP=96
K=4


@njit(cache=True,inline="always")
def word(seq,base,mask):
    k=0
    for j in mask:
        v=seq[base+j]
        if v>=9:
            return -1
        k=k*9+v
    return k


@njit(cache=True)
def index(seq,offset,length,mask,cap):
    n=9**len(mask)
    counts=np.zeros(n,np.int32)
    tokens=np.full(len(seq),-1,np.int32)
    for q in range(len(length)):
        for j in range(length[q]-mask[-1]):
            key=word(seq,offset[q]+j,mask)
            if key>=0:
                tokens[offset[q]+j]=key
                counts[key]+=1
    suppressed=0
    starts=np.zeros(n+1,np.int64)
    for key in range(n):
        if counts[key]>cap:
            suppressed+=counts[key]
            counts[key]=0
        starts[key+1]=starts[key]+counts[key]
    owner=np.empty(starts[-1],np.int32)
    pos=np.empty_like(owner)
    for q in range(len(length)):
        for j in range(length[q]-mask[-1]):
            key=tokens[offset[q]+j]
            if key>=0 and counts[key]>0:
                a=starts[key+1]-counts[key]
                owner[a],pos[a]=q,j
                counts[key]-=1
    return tokens,starts,owner,pos,suppressed


@njit(cache=True,parallel=True)
def rank(offset,length,masks,tokens,starts,owner,pos):
    n=len(length)
    ids=np.full((n,2*K),-1,np.int32)
    priority=np.zeros((n,2*K),np.float64)
    diag=np.zeros((n,2*K),np.int32)
    work=np.zeros((get_num_threads(),n,8),np.int32)
    for q in prange(n):
        state=work[get_thread_id()]
        used=0
        for j in range(length[q]):
            key=tokens[offset[q]+j]
            if key<0:
                continue
            for p in range(starts[key],starts[key+1]):
                target=owner[p]
                if target==q:
                    continue
                v=state[target]
                if not v[0]:
                    state[used,6]=target
                    used+=1
                elif j==v[1]:
                    continue
                elif pos[p]>v[2] and abs((pos[p]-v[2])-(j-v[1]))<=8:
                    v[3]+=1
                    v[4]+=1
                    if v[4]>v[5]:
                        v[5]=v[4]
                        # Position offset at the right end of the longest coherent chain.
                        v[7]=pos[p]-j
                else:
                    v[4]=0
                v[0]+=1
                v[1],v[2]=j,pos[p]
        for j in range(used):
            t=state[j,6]
            v=state[t]
            if v[3]:
                overlap=False
                for block in range(masks.shape[1]):
                    if masks[q,block]&masks[t,block]:
                        overlap=True
                        break
                value=(4.*v[3]+v[0])**2/(length[t]+40.)
                lo=K if overlap else 0
                for i in range(lo,lo+K):
                    if value>priority[q,i] or (value==priority[q,i] and t<ids[q,i]):
                        for m in range(lo+K-1,i,-1):
                            priority[q,m],ids[q,m],diag[q,m]=priority[q,m-1],ids[q,m-1],diag[q,m-1]
                        ids[q,i],priority[q,i],diag[q,i]=t,value,v[7]
                        break
            for i in range(6):
                v[i]=0
            v[7]=0
    return ids,priority,diag


def pack(ids_a,priority_a,diag_a,masks):
    n=len(masks)
    vectors=[]
    for trial,(ids,priority,diag) in enumerate(zip(ids_a,priority_a,diag_a)):
        x,col=np.nonzero(ids>=0)
        y=ids[x,col]
        if np.any(x==y) or np.any((col>=K)!=np.any(masks[x]&masks[y],axis=1)):
            raise ValueError("Invalid class or self prediction")
        key=np.minimum(x,y)*n+np.maximum(x,y)
        vectors.append((key,trial*2+(y<x).astype(int),col%K+1,priority[x,col],
                      np.where(y<x,-diag[x,col],diag[x,col])))
    k,c,r,p,d=(np.concatenate(arr) for arr in zip(*vectors))
    keys,i=np.unique(k,return_inverse=True)
    if len(np.unique(i*4+c))!=len(i):
        raise ValueError("Repeated proposal")
    ranks=np.full((len(keys),4),K+1,np.int8)
    ranks[i,c]=r
    weights=np.zeros((len(keys),4))
    weights[i,c]=p
    shifts=np.zeros((len(keys),4),np.int32)
    shifts[i,c]=d
    a,b=np.divmod(keys,n)
    return dict(a=a.astype(np.int32),b=b.astype(np.int32),ranks=ranks,priority=weights,shifts=shifts,
                overlap=np.any(masks[a]&masks[b],axis=1))


def nominate(profiles,clock):
    seq=profiles["seq"]
    length,offset,masks=[profiles[k] for k in ("length","offset","masks")]
    if np.any(length<1) or not np.array_equal(offset,np.r_[0,np.cumsum(length)[:-1]]) or length.sum()!=len(seq):
        raise ValueError("Invalid layout")
    reduced=prefilter._remap_flat(seq,prefilter.REDUCED_ALPHA,len(seq))
    choices=[]
    stats=[]
    for mask in WORDS:
        label="".join(map(str,mask))
        with timed(clock,"index_"+label):
            tok,starts,owner,pos,removed=index(reduced,offset,length,np.array(mask),CAP)
        with timed(clock,"rank_"+label):
            choice=rank(offset,length,masks,tok,starts,owner,pos)
            choices.append(choice)
            stats.append(dict(word=label,profiles=len(length),postings=len(owner),suppressed=int(removed),
                          distinct_disjoint=int((choice[0][:,:K]>=0).sum()),overlap=int((choice[0][:,K:]>=0).sum())))
        del tok,starts,owner,pos
    return pack(*zip(*choices),masks),stats


def run(d,dest):
    bank.validate()
    dest.mkdir()
    clock={}
    with timed(clock,"load"):
        data,_=bank.load(d)
    if get_num_threads()!=task_cpus():
        raise ValueError("Thread allocation mismatch")
    z,stats=nominate(data,clock)
    table(dest/"seeds.tsv",stats)
    np.savez_compressed(dest/"choices.npz",**z)
    print("unique",len(z["a"]),"disjoint",np.sum(~z["overlap"]))
    write(dest/"verified.json",dict(dataset=d,job=os.environ["SLURM_JOB_ID"],clock=clock,cpu=task_cpus(),
          bank=digest(REC/f"results/R227b-{d}/verified.json"),code=digest(__file__),
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
