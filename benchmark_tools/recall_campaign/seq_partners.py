"""R418. Label-free, independent explicit Seq relationship proposals per pair of taxa."""
import os
import sys

import numpy as np
from numba import njit

from teacher_data import Input
from common import WORKING,REC,write,timed,digest
from screen_bridge import get_hits
from screen_combine import cache
from report import table
from scores import group_stats
from seq_ambiguity import prepare,fill,LIMIT,validate


@njit(cache=True)
def top_two(w,lo,hi,i,chosen,best,nxt):
    best[i] = nxt[i] = 0.
    chosen[i] = -1
    for j in range(lo,hi):
        value = w[i,j]
        if value>best[i]:
            nxt[i] = best[i]
            best[i] = value
            chosen[i] = j
        elif value>nxt[i]:
            nxt[i] = value


@njit(cache=True)
def competing(idx,starts,offset,active,sp,affinity,bound):
    n = len(sp)
    keys = np.empty(bound,np.int64)
    features = np.zeros((bound,3),np.float64)
    best,nxt = np.empty(LIMIT),np.empty(LIMIT)
    chosen = np.empty(LIMIT,np.int64)
    count = 0
    total = 0
    for group in active:
        genes = idx[starts[group]:starts[group+1]]
        m = len(genes)
        w = affinity[offset[group]:offset[group+1]].reshape((m,m))
        aa = 0
        while aa<m:
            ab = aa+1
            while ab<m and sp[genes[ab]]==sp[genes[aa]]:
                ab += 1
            ba = ab
            while ab-aa>=2 and ba<m:
                bb = ba+1
                while bb<m and sp[genes[bb]]==sp[genes[ba]]:
                    bb += 1
                if bb-ba>=2:
                    total += (ab-aa)*(bb-ba)
                    for i in range(aa,ab):
                        top_two(w,ba,bb,i,chosen,best,nxt)
                    for j in range(ba,bb):
                        top_two(w,aa,ab,j,chosen,best,nxt)
                    for i in range(aa,ab):
                        for j in range(ba,bb):
                            if w[i,j]>=min(best[i],best[j]):
                                continue
                            if count>=bound:
                                raise ValueError("Underestimated closure")
                            a,b = genes[i],genes[j]
                            keys[count] = min(a,b)*n+max(a,b)
                            # i-v and j-u are the two preferred cross-species matches.
                            v,u = chosen[i],chosen[j]
                            if chosen[v]==i and chosen[u]==j:
                                gap = min(1.-max(nxt[i],nxt[v])/best[i],
                                          1.-max(nxt[j],nxt[u])/best[j])
                                if gap>0.:
                                    features[count,0] = gap
                                    within = max(w[i,u],w[j,v])
                                    protected = min(gap,1.-within/min(best[i],best[j]))
                                    if protected>0.:
                                        features[count,1] = protected
                                        if min(w[i,u],w[j,v])>0.:
                                            features[count,2] = protected
                            count += 1
                ba = bb
            aa = ab
    return keys[:count],features[:count],total


def proposals(groups,sp,hits,stats):
    g,idx,starts,offset,active,rank = prepare(groups,sp)
    w = fill(g,offset,rank,*hits)
    key,evidence,tested = competing(idx,starts,offset,active,sp,w,stats["cross_pairs"])
    k = np.argsort(key)
    keys = key[k]
    if np.any(np.diff(keys)<=0):
        raise ValueError("Duplicate proposal")
    a,b = divmod(keys,len(sp))
    if np.any((a>=b)|(g[a]!=g[b])|(sp[a]==sp[b])):
        raise ValueError("Nonmember or within-species")
    return keys,evidence[k],tested


def policies(evidence):
    if not np.isfinite(evidence).all() or np.any(np.diff(evidence,axis=1)>0):
        raise ValueError("Inconsistent score separation")
    yield "alternative",np.ones(len(evidence),bool)
    for j,label in enumerate(("anchor","guard","observed")):
        for gap in (0.,.05,.15,.30,.50):
            yield f"{label}:{gap:.2f}",evidence[:,j]>gap


def infer(d,groups,dest,clock):
    with timed(clock,"control"):
        d.checkpoint = d.out/WORKING/"high_sensitivity_checkpoint"
        hits = get_hits(d)
        stats = group_stats(groups,d.sp)
    with timed(clock,"competition"):
        keys,evidence,tested = proposals(groups,d.sp,hits,stats)
        counts = []
        for label,mask in policies(evidence):
            k = int(mask.sum())
            counts.append(dict(policy=label,closure=stats["cross_pairs"],eligible=tested,
                          dropped=k,total=stats["cross_pairs"]-k))
    with timed(clock,"write"):
        table(dest/"counts.tsv",counts)
        np.savez_compressed(dest/"proposals.npz",groups=groups,keys=keys,evidence=evidence)
    write(dest/"verified.json",dict(dataset=d.name,stats=stats,job=os.environ["SLURM_JOB_ID"],
         code=digest(__file__),clock=clock,files={k:digest(dest/k) for k in ("counts.tsv","proposals.npz")}))


if __name__=="__main__":
    validate()
    dest = REC/"results"/sys.argv[2]
    dest.mkdir()
    d = Input(sys.argv[1])
    infer(d,cache(d,"R135","seq")["groups"],dest,{})
