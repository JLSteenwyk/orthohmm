"""R190. Verify complete HMM support inside proposed joins without consulting truth."""
import os
import sys
from types import SimpleNamespace

import numpy as np
import orthohmm.orthohmm
import leidenalg._c_leiden
from orthohmm.search import engine, secondary

from candidate import extra_pairs
from check_secondary import prepare
from common import REC, digest, task_cpus, timed, write
from family_space import compact, edge_keys
from lineage_bridge import BASES
from report import table
from scope import composition
from screen_combine import cache
from spaced_bridge import assemble, policies
from spaced_search import existing
from stress_cli import validate


def proposals(g,sp,f):
    sizes,_,_,masks=composition(g,sp)
    for name,use,dual in policies(f):
        if name not in BASES:
            continue
        new,changed,additional,joins=assemble(f,use,dual,g,sizes,masks)
        joined=use&(new[f["x"]]==new[f["y"]])
        keys=np.unique(f["key"][joined])
        a,b=np.divmod(keys,len(g))
        extra=extra_pairs(len(g),g,new,sp,np.flatnonzero(changed))
        x,y=np.divmod(extra,len(g))
        k,counts=np.unique(edge_keys(g,x,y),return_counts=True)
        if (joins!=len(keys) or len(np.unique(np.r_[a,b]))!=2*joins or len(extra)!=additional
                or not np.array_equal(keys,k) or not np.array_equal(sizes[a]*sizes[b],counts)
                or len(extra)!=len(np.unique(extra))):
            raise ValueError("Expected exact matching closure")
        yield name,dict(a=a,b=b,n=counts),extra


def rescore(db,sp,extra,cpu):
    n=len(sp)
    x,y=np.divmod(extra,n)
    if np.any(x>=y) or np.any(x<0) or np.any(sp[x]==sp[y]) or np.any(np.diff(extra)<=0):
        raise ValueError("Expected unique, increasing cross-species keys")
    keys=np.sort(np.r_[extra,y*n+x])
    q,t=np.divmod(keys,n)
    active,counts=np.unique(q,return_counts=True)
    lengths=db.lengths[active]
    flat=secondary._gather(db.flat_sequences,db.offsets[active],lengths)
    packed=secondary.SpeciesSequences("validation",range(len(active)),flat,
                                      np.cumsum(lengths,dtype=np.int64)-lengths,lengths)
    # Target sequences are packed for efficiency; retain original search-space sizes.
    target_size=np.bincount(sp,weights=db.lengths).astype(np.int64)[sp[active]]
    matrix="BLOSUM62"
    hits=engine._score_candidates(packed,packed,np.searchsorted(active,t).astype(np.int32),
              np.r_[0,np.cumsum(counts,dtype=np.int64)],engine.get_matrix(matrix),
              engine.get_background_freqs(matrix),*engine.get_ka_params(matrix),
              64,cpu,use_gpu=False,database_sizes=target_size)
    if (not np.array_equal(q,active[hits.query_indices]) or not np.array_equal(t,active[hits.target_indices])
            or not np.isfinite(hits.scores).all() or np.any(np.isnan(hits.evalues))):
        raise ValueError("Invalid HMM result")
    return dict(keys=keys,score=hits.scores,evalue=hits.evalues)


def verify_overlap(n,evidence,prior):
    k=prior["x"].astype(np.int64)*n+prior["y"]
    _,i,j=np.intersect1d(k,evidence["keys"],return_indices=True)
    if not np.array_equal(prior["score"][i],evidence["score"][j]):
        raise ValueError("HMM scores changed")
    if "e" in prior and not np.array_equal(prior["e"][i],evidence["evalue"][j]):
        raise ValueError("Calibration changed")
    return j


def run(name,dest):
    validate()
    if not engine.is_c_available():
        raise ValueError("Need frozen CPU kernel")
    cpu=task_cpus()
    dest.mkdir()
    clock={}
    d=SimpleNamespace(name=name)
    with timed(clock,"inputs"):
        checkpoint,db,sp,_=prepare(name)
    with timed(clock,"proposals"):
        blocks=[]
        stats=[]
        for mode in ("seq","phy"):
            g=compact(cache(d,"R135",mode)["groups"])
            for base,info,extra in proposals(g,sp,cache(d,"R186",mode)):
                blocks.append(extra)
                stats.append(dict(dataset=name,mode=mode,base=base,joins=len(info["a"]),pairs=len(extra)))
        if len(blocks)!=2*len(BASES):
            raise ValueError("Missing proposal")
        pool=np.unique(np.concatenate(blocks))
        print(len(pool),stats,flush=True)
    with timed(clock,"search"):
        evidence=rescore(db,sp,pool,cpu)
    with timed(clock,"validate"):
        keys=evidence["keys"]
        prior=existing(checkpoint,name,keys,np.arange(len(keys)),evidence["score"],len(sp))
        spaced=verify_overlap(len(sp),evidence,cache(d,"R185","hits"))
        if len(spaced)<max(r["joins"] for r in stats):
            raise ValueError("Fewer anchors than proposed joins")
        old=prior!=0
        old[spaced]=True
        sig=evidence["evalue"]<1e-4
        print("significant",sig.sum(),"spaced",len(spaced),"novel",(sig&~old).sum())
        np.savez(dest/"evidence.npz",**evidence)
        table(dest/"counts.tsv",stats)
    write(dest/"verified.json",dict(dataset=name,job=os.environ["SLURM_JOB_ID"],clock=clock,
          cpus=cpu,source=digest(__file__),kernel=digest(engine.__file__),
          directed=len(keys),spaced=len(spaced),previous=int((prior!=0).sum()),
          significant=int(sig.sum()),novel=int((sig&~old).sum()),
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
