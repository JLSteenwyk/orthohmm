"""R232. Differential check of optional weighted profiles versus R138 scalar counts."""
import importlib.util
import os
from pathlib import Path
import sys
import time
from hashlib import sha256

import numpy as np

import orthohmm.orthohmm
import leidenalg._c_leiden
from orthohmm.search import msa_profile as old,sequence_weights as weights
from orthohmm.search.matrices import get_matrix,get_background_freqs
from common import REC,digest,timed,write
from report import table
from stress_cli import validate


def loaded(directory,name):
    key="orthohmm.search._trial_"+name
    spec=importlib.util.spec_from_file_location(key,directory/(name+".py"))
    module=importlib.util.module_from_spec(spec)
    sys.modules[key]=module
    spec.loader.exec_module(module)
    return module


def cases():
    rng=np.random.default_rng(139307)
    for rows,cols in ((2,390),(5,2200),(8,650),(19,1024),(40,1025),(80,834),(200,550),(201,550)):
        for noise in (0.05,0.75):
            consensus=rng.integers(0,20,(1,cols),dtype=np.int8)
            alt=rng.integers(0,21,(rows,cols),dtype=np.int8)
            msa=np.where(rng.random((rows,cols))<noise,alt,consensus)
            msa[rng.random((rows,cols))<0.1]=20
            msa[:,::31]=20
            msa[-1,::3]=20
            yield msa,noise,np.arange(rows,dtype=np.int32)//2


def measure(m,w,msa,labels):
    matrix=get_matrix("BLOSUM62")
    bg=get_background_freqs("BLOSUM62")
    start=time.perf_counter()
    a=w.profile_sequence_weights(msa,"species_henikoff_cluster",labels)
    mid=time.perf_counter()
    p=m.compute_pssm(msa,matrix,bg,sequence_weights=a)
    finish=time.perf_counter()
    return (a,*p),dict(weight_s=mid-start,column_s=finish-mid,total_s=finish-start)


def run(dest,build):
    validate()
    dest.mkdir()
    original=Path(old.__file__).resolve().parent
    if original!=REC/"frozen01/orthohmm/search":
        raise ValueError("Incorrect baseline")
    current=REC/build/"orthohmm/search"
    trial=loaded(current,"msa_profile"),loaded(current,"sequence_weights")
    sets=list(cases())
    output=[]
    prior={}
    clock={}
    with timed(clock,"measure"):
        for i in range(4):
            order=[("control",(old,weights)),("trial",trial)]
            for j,(msa,noise,sp) in enumerate(sets):
                for label,(p,w) in order[::1 if (i+j)%2==0 else -1]:
                    res,cost=measure(p,w,msa,sp)
                    hashes=tuple(sha256(x.tobytes()).hexdigest() for x in res)
                    if prior.setdefault(j,hashes)!=hashes:
                        raise ValueError(f"Numerical mismatch {label} {j}")
                    output.append(dict(arm=label,block=i,case=j,rows=len(msa),columns=msa.shape[1],
                       noise=noise,**cost,signature=sha256(repr(hashes).encode()).hexdigest()))
    table(dest/"micro.tsv",output)
    write(dest/"verified.json",dict(dataset="columns",job=os.environ["SLURM_JOB_ID"],clock=clock,
          builds={d.parents[1].name:{f:digest(d/f) for f in ("msa_profile.py","sequence_weights.py")}
                  for d in (original,current)},code=digest(__file__),files={"micro.tsv":digest(dest/"micro.tsv")}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1],sys.argv[2])
