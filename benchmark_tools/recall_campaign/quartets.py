"""R114: test duplication alternatives for proposed calls using alignment distances."""
import argparse
import os
from collections import defaultdict

from Bio import SeqIO
import numba
from numba import njit,prange
import numpy as np

from common import REC,read,write,digest,task_cpus,timed
from reference import Dataset
from screen_combine import cache


@njit(cache=True,parallel=True)
def alignment_scores(chars):
    """Identical non-gap sites divided by mean ungapped length."""
    n,k=chars.shape
    out=np.zeros((n,n))
    lengths=np.count_nonzero(chars!=45,axis=1)
    for i in prange(n):
        for j in range(i):
            s=0
            for l in range(k):
                s+=int(chars[i,l]==chars[j,l] and chars[i,l]!=45)
            out[i,j]=out[j,i]=2.*s/max(1,lengths[i]+lengths[j])
    return out


@njit(cache=True)
def quartet(sim,sp,x,y):
    """Best rival pairing in nearby 2x2 copy quartets; no candidate labels used."""
    n=len(sim)
    m=int(sp.max())+1
    top=np.full((n,m),-1,np.int32)
    second=top.copy()
    for i in range(n):
        for j in range(n):
            if i==j:
                continue
            t=sp[j]
            b=top[i,t]
            if b==-1 or sim[i,j]>sim[i,b]:
                second[i,t]=b
                top[i,t]=j
            elif second[i,t]==-1 or sim[i,j]>sim[i,second[i,t]]:
                second[i,t]=j
    scores=np.empty((len(x),7),np.float32)
    for r in range(len(x)):
        i,j=x[r],y[r]
        a,b=sp[i],sp[j]
        u,v=top[j,a],top[i,b]
        same_a,same_b=top[i,a],top[j,b]
        if u==i:
            u=second[j,a]
        if v==j:
            v=second[i,b]
        hit=sim[i,j]
        sa=sim[i,same_a] if same_a>=0 else 0.
        sb=sim[j,same_b] if same_b>=0 else 0.
        ca=sim[j,u] if u>=0 else 0.
        cb=sim[i,v] if v>=0 else 0.
        # A quartet favoring the two within-species copies permits recent
        # duplication; evidence against requires the crossed pairing to win.
        crossed=-2.
        direct=2.
        recent=-2.
        supported=0
        for p in (u,same_a):
            for q in (v,same_b):
                if p<0 or q<0:
                    continue
                first=hit+sim[p,q]
                other=sim[i,q]+sim[j,p]
                local=sim[i,p]+sim[j,q]
                crossed=max(crossed,other-max(first,local))
                direct=min(direct,first-max(other,local))
                recent=max(recent,local-max(other,first))
                if other>first and other>local:
                    supported+=1
        scores[r,0]=hit
        scores[r,1]=hit-max(ca,cb)
        scores[r,2]=hit-max(sa,sb)
        scores[r,3]=crossed
        scores[r,4]=direct
        scores[r,5]=recent
        scores[r,6]=min(hit-ca,sa-ca,hit-cb,sb-cb)
    return scores


def chars(path,name,genes,labels):
    f=path/"alignments"/name
    def fasta(file):
        records=list(SeqIO.parse(str(file),"fasta"))
        data={r.id:str(r.seq).upper() for r in records}
        if len(data)!=len(records) or sorted(data)!=[f"g{i:08d}" for i in range(len(genes))]:
            raise ValueError("Changed alignment tokens")
        return data
    data=fasta(f)
    source=fasta(path/"candidate_fastas"/name)
    if {k:v.replace("-","") for k,v in data.items()}!={k:v.replace("-","") for k,v in source.items()}:
        raise ValueError("Changed aligned sequences")
    order=np.argsort([labels[i] for i in genes])
    seq=[data[f"g{i:08d}"].encode("ascii") for i in np.argsort(order)]
    if len({len(s) for s in seq})!=1:
        raise ValueError("Unaligned data")
    return np.frombuffer(b"".join(seq),np.uint8).reshape(len(seq),-1)


def run(d,dest,clock,policy):
    with timed(clock,"setup"):
        source=cache(d,"R051","support")
        keys=source["keys"]
        left,right=np.divmod(keys,d.n)
        complete=np.zeros(len(keys),bool)
        evidence=np.full((len(keys),7),np.nan,np.float32)
        jobs=("R010","R036") if policy=="famsa" else ("R027","R047")
    hashes={}
    for job in jobs:
        with timed(clock,job):
            path=REC/f"results/{job}-qfo"
            ref=read(path/"verified.json")
            for file in ("calls.npz","records.json"):
                if digest(path/file)!=ref["files"][file]:
                    raise ValueError("Changed tree result")
            families=read(path/"records.json")
            membership=np.load(path/"calls.npz")["family"]
            family=membership[left]
            if not np.array_equal(family,membership[right]):
                raise ValueError("Cross-family candidate")
            order=np.argsort(family)
            starts=np.searchsorted(family[order],np.arange(len(families)+1))
            for i,group in enumerate(families):
                ids=order[starts[i]:starts[i+1]]
                if not len(ids):
                    continue
                genes=np.sort(group)
                if not np.all(membership[genes]==i) or complete[ids].any():
                    raise ValueError("Mismatched family")
                name=f"Family{i:07d}.faa"
                if not (path/"alignments"/name).exists():
                    if len(np.unique(d.sp[genes]))!=len(genes):
                        raise ValueError("Missing alignment")
                    continue
                aligned=chars(path,name,genes,d.names)
                hashes[job+"_"+name]=digest(path/"alignments"/name)
                scores=alignment_scores(aligned)
                a=np.searchsorted(genes,left[ids])
                b=np.searchsorted(genes,right[ids])
                evidence[ids]=quartet(scores,d.sp[genes],a,b)
                complete[ids]=True
                if i%50==0:
                    print(job,i,int(complete.sum()),flush=True)
    print("available",int(complete.sum()),"of",len(keys))
    np.savez(dest/"evidence.npz",keys=keys,values=evidence,complete=complete)
    write(dest/"hashes.json",hashes)
    write(dest/"verified.json",dict(dataset=d.name,clock=clock,job=os.environ["SLURM_JOB_ID"],
          code=digest(__file__),source=jobs,files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("dataset")
    p.add_argument("run")
    p.add_argument("policy",choices=("famsa","mafft"))
    args=p.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    numba.set_num_threads(task_cpus())
    clock={}
    with timed(clock,"load"):
        d=Dataset(args.dataset)
    run(d,dest,clock,args.policy)
