"""R469. Local validation scores for all pairs between independently nominated fragments.

The only proposals here are from the unlabelled R186 search (one spaced word
plus local extension and HMM significance). Include every competing fragment
link with a positive winning margin, not just accepted group merges.
"""
import os
import sys
from types import SimpleNamespace

import numpy as np
from numba import njit

import verify_spaces as prior
from common import REC,digest,task_cpus,timed,write
from report import table
from screen_combine import cache
from stress_cli import validate

engine = prior.engine
secondary = prior.secondary
compact = prior.compact


@njit(cache=True)
def expand(order,offsets,a,b,count):
    n = len(order)
    result = np.empty(count,np.int64)
    j = 0
    for p in range(len(a)):
        for x in order[offsets[a[p]]:offsets[a[p]+1]]:
            for y in order[offsets[b[p]]:offsets[b[p]+1]]:
                result[j] = min(x,y)*n+max(x,y)
                j += 1
    if j!=len(result):
        raise ValueError("Incomplete product")
    return result


def links(g,sp,f):
    if np.any(g<0) or np.max(g)>=len(g) or len(sp)!=len(g):
        raise ValueError("Incompatible labels")
    keys = np.unique(f["key"][f["gap"]>0])
    a,b = np.divmod(keys,len(g))
    if (np.any(a<0) or np.any(a>=b) or np.any(b>np.max(g))):
        raise ValueError("Require distinct sorted fragments")
    order = np.argsort(g,kind="stable")
    sizes = np.bincount(g)
    if np.any(sizes[a]*sizes[b]<=0) or np.any(sizes[a]+sizes[b]>200):
        raise ValueError("Unsupported fragment size")
    pairs = expand(order,np.r_[0,sizes.cumsum()],a,b,int(sizes[a]@sizes[b]))
    x,y = np.divmod(pairs,len(g))
    if np.any(sp[x]==sp[y]) or len(pairs)!=len(np.unique(pairs)):
        raise ValueError("Not disjoint")
    return keys,pairs


def score(db,sp,pairs,cpu,bands=(64,192)):
    n = len(sp)
    a,b = np.divmod(pairs,n)
    if (np.any(np.diff(pairs)<=0) or np.any(a<0) or np.any(a>=b)
            or np.any(sp[a]==sp[b])):
        raise ValueError("Bad cross product")
    keys = np.sort(np.r_[pairs,b*n+a])
    if not len(keys):
        return dict(keys=keys,**{f"{key}{band}":np.empty(0,float) for key in ("score","e") for band in bands})
    x,y = np.divmod(keys,n)
    active,counts = np.unique(x,return_counts=True)
    lens = db.lengths[active]
    flat = secondary._gather(db.flat_sequences,db.offsets[active],lens)
    packed = secondary.SpeciesSequences("local",range(len(active)),flat,lens.cumsum(dtype=np.int64)-lens,lens)
    target = np.searchsorted(active,y).astype(np.int32)
    sizes = np.bincount(sp,weights=db.lengths).astype(np.int64)[sp[active]]
    result = dict(keys=keys)
    for band in bands:
        matrix = "BLOSUM62"
        hit = engine._score_candidates(packed,packed,target,np.r_[0,counts.cumsum(dtype=np.int64)],
              engine.get_matrix(matrix),engine.get_background_freqs(matrix),
              *engine.get_ka_params(matrix),band,cpu,use_gpu=False,database_sizes=sizes)
        if (not np.array_equal(x,active[hit.query_indices]) or not np.array_equal(y,active[hit.target_indices])
                or not np.isfinite(hit.scores).all() or np.isnan(hit.evalues).any()):
            raise ValueError("Changed pair order or invalid scores")
        result[f"score{band}"] = hit.scores
        result[f"e{band}"] = hit.evalues
        print(band,len(keys),int(np.sum(hit.evalues<1e-4)),flush=True)
    if 64 in bands and 192 in bands and ((result["score192"]<result["score64"]).any() or
                                          (result["e192"]>result["e64"]).any()):
        raise ValueError("Non-monotone Viterbi scores")
    return result


def run(name,dest):
    validate()
    if not engine.is_c_available():
        raise ValueError("Native kernel required")
    dest.mkdir()
    clock = {}
    cpu = task_cpus()
    d = SimpleNamespace(name=name)
    stats,more = [],[]
    with timed(clock,"prepare"):
        checkpoint,db,sp,_ = prior.prepare(name)
        for mode in ("seq","phy"):
            g = compact(cache(d,"R135",mode)["groups"])
            k,p = links(g,sp,cache(d,"R186",mode))
            more.append(p)
            stats.append(dict(mode=mode,links=len(k),pairs=len(p)))
        pool = np.unique(np.concatenate(more))
        print(stats,len(pool),flush=True)
    with timed(clock,"viterbi"):
        evidence = score(db,sp,pool,cpu)
        keys = evidence["keys"]
    with timed(clock,"audit"):
        small = dict(keys=keys,score=evidence["score64"],evalue=evidence["e64"])
        old = cache(d,"R190","evidence")
        shared,s,t = np.intersect1d(keys,old["keys"],assume_unique=True,return_indices=True)
        if len(shared)!=len(old["keys"]) or any(not np.array_equal(small[k][s],old[k][t])
                                              for k in ("score","evalue")):
            raise ValueError("R190 changed")
        previous = prior.existing(checkpoint,name,keys,np.arange(len(keys)),small["score"],len(sp))
        overlap = prior.verify_overlap(len(sp),small,cache(d,"R185","hits"))
        if len(overlap)<max(v["links"] for v in stats):
            raise ValueError("Lost spaced nominee")
        np.savez(dest/"evidence.npz",**evidence)
        table(dest/"counts.tsv",stats)
    write(dest/"verified.json",dict(dataset=name,job=os.environ["SLURM_JOB_ID"],clock=clock,
          cpus=cpu,code=digest(__file__),engine=digest(engine.__file__),links=len(keys),
          original=int((previous!=0).sum()),overlap=len(overlap),old_local=len(shared),
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
