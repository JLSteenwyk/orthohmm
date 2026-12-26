"""R229. Banded local comparison of weighted profile emissions versus two controls."""
import ctypes as ct
import os
import sys

import numpy as np
from profile_nominate import K
import profile_bank as bank
from common import REC,HERE,read,digest,timed,write,task_cpus
from report import table
from orthohmm.search.matrices import get_matrix

LIB=REC/"columns1.so"
WIDTH=80


def decode(emissions,bg):
    """Approximate match posteriors from rounded half-bit scores; factor out background."""
    if (bg.shape!=(20,) or not np.isfinite(bg).all() or bg.min()<.001 or
            not np.isclose(bg.sum(),1.) or emissions.shape!=(len(emissions),20)
            or emissions.dtype!=np.int8):
        raise ValueError("Invalid emission model")
    values=np.empty(emissions.shape,dtype=np.float32)
    for start in range(0,len(values),50000):
        chunk=slice(start,start+50000)
        p=np.exp2(.5*emissions[chunk].astype(np.float64))*bg
        p/=p.sum(axis=1,keepdims=True)
        values[chunk]=p/np.sqrt(bg)
    return values


def align(lib,m,length,offset,seq,values,pairs,workers,width=WIDTH):
    n=len(length)
    if (not 0<n<2**29 or length.shape!=(n,) or length.dtype!=np.int32
            or length.min()<1 or length.max()>2**20 or offset.dtype!=np.int64
            or not np.array_equal(offset,np.r_[0,np.cumsum(length)[:-1]])
            or seq.shape!=(int(length.sum()),) or seq.dtype!=np.uint8 or np.any(seq>=20)
            or m.dtype!=np.int8 or m.shape!=(20,20) or np.max(np.abs(m.astype(float)))>20
            or values.shape!=(len(seq),20) or values.dtype!=np.float32 or not np.isfinite(values).all()
            or values.min()<0 or values.max()>33 or not 1<=workers<=256 or not 0<=width<=2**20
            or len(pairs)>2**27 or pairs.shape!=(len(pairs),3) or pairs.dtype!=np.int32
            or pairs[:,:2].min(initial=0)<0 or pairs[:,:2].max(initial=0)>=n
            or np.max(np.abs(pairs[:,2].astype(np.int64)),initial=0)>2**20):
        raise ValueError("Invalid library or band")
    out=np.zeros((len(pairs),6),np.int32)
    fn=ct.CDLL(str(lib)).align_many
    fn.argtypes=[ct.c_int32]*4+[ct.c_void_p]*7
    fn.restype=ct.c_int32
    arrays=(values,seq,m,length,offset,pairs,out)
    if any(not a.flags.c_contiguous or not a.flags.aligned for a in arrays):
        raise ValueError("Invalid memory layout")
    if fn(len(out),workers,int(length.max()),width,*(a.ctypes.data for a in arrays)):
        raise RuntimeError("Could not compare profiles")
    longest=np.minimum(length[pairs[:,0]],length[pairs[:,1]])
    if (np.any(out<0) or np.any(out[:,1::2]>longest[:,None])
            or np.any((out[:,1::2]==0)!=(out[:,::2]==0))):
        raise ValueError("Invalid score or coverage")
    return out


def pairs(z):
    # Choose diagonal by lowest nomination rank, then highest raw support.
    if np.any(z["ranks"].min(axis=1)>K) or np.any(z["a"]>=z["b"]):
        raise ValueError("Invalid candidate pair")
    sel=np.lexsort((-z["priority"],z["ranks"]),axis=1)[:,0]
    shift=z["shifts"][np.arange(len(sel)),sel]
    return np.column_stack((z["a"],z["b"],shift)).astype(np.int32)


def score(data,emission,z,threads,clock):
    with timed(clock,"decode"):
        if not np.array_equal(data["transition"],[0,-12,-12,-1,-3,-1,-3]):
            raise ValueError("Affine costs changed")
        values=decode(emission,data["background"])
        matrix=np.ascontiguousarray(get_matrix("BLOSUM62"))
        ab=pairs(z)
    with timed(clock,"comparison"):
        output=align(LIB,matrix,data["length"],data["offset"],data["seq"],values,ab,threads)
    return output


def verified(d):
    folder=REC/f"results/R228-{d}"
    prior=read(folder/"verified.json")
    if (prior["files"]["choices.npz"]!=digest(folder/"choices.npz") or
            prior["bank"]!=digest(REC/f"results/R227b-{d}/verified.json")):
        raise ValueError("Changed nominations")
    return dict(np.load(folder/"choices.npz"))


def run(d,dest):
    bank.validate()
    threads=task_cpus()
    dest.mkdir()
    clock={}
    with timed(clock,"load"):
        data,emission=bank.load(d)
        z=verified(d)
    output=score(data,emission,z,threads,clock)
    np.save(dest/"scores.npy",output)
    stats=[]
    for kind,mask in (("disjoint",~z["overlap"]),("overlap",z["overlap"])):
        records=output[mask]
        stats.append(dict(scope=kind,count=len(records),
                 min_20bits=int((records[:,0]>=20*128).sum()),
                 reverse_20bits=int((records[:,2]>=20*128).sum()),
                 excess_20bits=int((records[:,0]-records[:,2]>=20*128).sum()),
                 consensus_20bits=int((records[:,4]>=20*128).sum())))
    table(dest/"signal.tsv",stats)
    write(dest/"verified.json",dict(dataset=d,job=os.environ["SLURM_JOB_ID"],clock=clock,
          cpu=threads,width=WIDTH,code=digest(__file__),kernel=digest(HERE/"profile_columns.c"),
          lib=digest(LIB),nomination=digest(REC/f"results/R228-{d}/verified.json"),
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
