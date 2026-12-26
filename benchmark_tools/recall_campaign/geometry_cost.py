"""R505: benchmark intact target searches on a prospective label-blind sample."""
from functools import partial
import os
import sys
import time
from unittest.mock import patch

import numpy as np
import band_probe as probe
import displaced as policy
from common import REC,digest,task_cpus,timed,write
from report import table

ARMS=("control","wide","offset","cyclic")


def design(sizes):
    rng=np.random.default_rng(61125)
    order=rng.permutation(len(sizes)).tolist()
    if len(order)<12:
        raise ValueError("Need at least 12 taxa")
    for block,(a,b) in enumerate(zip(order,order[1:]+order[:1])):
        if block==12:
            break
        n=sizes[a]
        loc=np.sort(rng.choice(n,min(512,n),replace=False))
        start=block%4
        yield a,b,loc,ARMS[start:]+ARMS[:start]


def warm():
    # Exercise retesting even if the sampled proteomes have no circular matches.
    x=np.random.default_rng(6167).integers(0,20,322,np.uint8)
    a,b=probe.take([x]),probe.take([np.roll(x,101),x])
    for arm in ARMS:
        outcome,t=run_arm(a,b,arm)
        if outcome.candidate_count!=2 or (arm in ARMS[2:] and t["retry"]!=1):
            raise ValueError("Unexpected activation")


def run_arm(query,target,arm):
    stats=[]
    if arm in ARMS[2:]:
        score=partial(policy.evaluate,cycle=arm=="cyclic",stats=stats)
    else:
        score=partial(policy.SCORE,use_gpu=False)
    options=dict(kmer_k=4,n_threads=1,band_width=192 if arm=="wide" else 64,
                 max_candidates_per_query=100)
    with patch.object(policy.engine,"_score_candidates",score):
        w,c=time.monotonic(),time.process_time()
        search=policy.PRIMARY(query,target,"BLOSUM62",**options)
        duration,cpu=time.monotonic()-w,time.process_time()-c
    if len(stats)!=int(arm in ARMS[2:]):
        raise ValueError("Wrong scorer")
    return search,dict(wall_s=duration,cpu_s=cpu,retry=sum(stats))


def archived(path,sp,membership):
    """Stream only the query -> chosen target records from the production archive."""
    q,t,s=(np.load(path/f"hit_{k}.npy",mmap_mode="r") for k in ("queries","targets","scores"))
    if not (q.shape==t.shape==s.shape):
        raise ValueError("Misaligned archive")
    chunk=[]
    for i in range(0,len(q),2_000_000):
        x,y,w=(v[i:i+2_000_000] for v in (q,t,s))
        keep=membership[x]==sp[y]
        chunk.append((x[keep].astype(np.int64)*len(sp)+y[keep],w[keep]))
    return tuple(np.concatenate(v) for v in zip(*chunk,strict=True))


def unique(keys,scores):
    loc=np.argsort(keys)
    if scores.shape!=keys.shape or (np.diff(keys[loc])<=0).any():
        raise ValueError("Duplicate or unmatched hit")
    return keys[loc],scores[loc]


def activity(base,obs,selective):
    if any(not np.array_equal(getattr(base,k),getattr(obs,k))
           for k in ("query_indices","target_indices")):
        raise ValueError("Different candidates")
    a,b=base.evalues<1e-4,obs.evalues<1e-4
    neq=base.scores!=obs.scores
    if (a&~b).any() or (selective and (np.any(a&neq) or
            not np.array_equal(base.evalues[a],obs.evalues[a]))):
        raise ValueError("Lost or altered original hit")
    return dict(candidates=len(a),significant=int(b.sum()),gained=int((~a&b).sum()),
                changed_prior=int((a&neq).sum()))


def main(name,dest):
    probe.validate()
    if task_cpus()!=1:
        raise ValueError("Wrong CPU count")
    dest.mkdir()
    clock={}
    with timed(clock,"activation"):
        warm()
    with timed(clock,"sample"):
        path,db,sp,sets=probe.prepare(name)
        plan=list(design([len(ids) for _,ids in sets]))
        membership=np.full(len(sp),-1,np.int32)
        for i,j,pos,_ in plan:
            src,dst=sets[i][1][pos],sets[j][1]
            if len(set(sp[src]))!=1 or len(set(sp[dst]))!=1 or sp[src[0]]==sp[dst[0]]:
                raise ValueError("Wrong sampling frame")
            membership[src]=sp[dst[0]]
        expected=unique(*archived(path,sp,membership))
    result=[]
    checks=[]
    with timed(clock,"search"):
        for block,(i,j,pos,order) in enumerate(plan):
            src=sets[i][1][pos]
            target,ids=sets[j]
            query=probe.take([db.get_sequence(g) for g in src])
            attempts={arm:run_arm(query,target,arm) for arm in order}
            initial,ref=attempts["control"]
            indices=src[initial.query_indices].astype(np.int64)*len(sp)+ids[initial.target_indices]
            sig=initial.evalues<1e-4
            checks.append((indices[sig],initial.scores[sig]))
            artifact=dict(query=src,pairs=indices)
            for place,(arm,(obs,cost)) in enumerate(attempts.items()):
                stats=activity(initial,obs,arm in ARMS[2:])
                result.append(dict(block=block,source=int(sp[src[0]]),target=int(sp[ids[0]]),
                    queries=len(pos),targets=len(ids),arm=arm,place=place,**stats,**cost,
                    cpu_ratio=cost["cpu_s"]/ref["cpu_s"],wall_ratio=cost["wall_s"]/ref["wall_s"]))
                artifact[arm+"_scores"]=obs.scores
                artifact[arm+"_evalues"]=obs.evalues
            np.savez_compressed(dest/f"batch{block}.npz",**artifact)
            print(block,len(src),len(indices),int(sig.sum()),flush=True)
    with timed(clock,"verify"):
        test=unique(*(np.concatenate(v) for v in zip(*checks,strict=True)))
        if any(not np.array_equal(a,b) for a,b in zip(expected,test,strict=True)):
            raise ValueError("Different frozen score or hit set")
        table(dest/"activity.tsv",result)
    write(dest/"verified.json",dict(dataset=name,job=os.environ["SLURM_JOB_ID"],clock=clock,
         checkpoint=digest(path/"manifest.json"),hits=len(test[0]),code=digest(__file__),
         policy=digest(policy.__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    main(sys.argv[1],REC/"results"/sys.argv[2])
