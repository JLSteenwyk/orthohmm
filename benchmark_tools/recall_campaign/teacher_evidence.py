"""Endogenous, symmetric evidence on HMM-leader pairs without species or family IDs."""
import numpy as np
from numba import njit
from orthohmm import recovery_evidence as rec


def domains(pre,can,sp):
    free=(np.bincount(can)[can]==1)&(np.bincount(pre)[pre]>1)
    disabled=np.zeros(int(pre.max())+1,bool)
    disabled[pre[free]]=True
    n=len(can)
    lo=np.full(n,n,np.int64)
    hi=np.full(n,-1,np.int64)
    np.minimum.at(lo,can,pre)
    np.maximum.at(hi,can,pre)
    width=int(sp.max())+1
    taxa=np.bincount(np.unique(can.astype(np.int64)*width+sp)//width,minlength=n)
    sizes=np.bincount(can,minlength=n)
    trusted=(lo==hi)&(taxa>=2)&(sizes>taxa)
    teacher=trusted[can]&~disabled[pre]
    return teacher,free


@njit(cache=True)
def pairs(pre,can,sp,teacher,free,h):
    n=len(sp)
    result=np.empty(len(h.target),np.int64)
    count=0
    for a in range(n):
        if not (teacher[a] or free[a]):
            continue
        for i in range(h.offsets[a],h.offsets[a+1]):
            b=h.target[i]
            if pre[a]!=pre[b] or sp[a]==sp[b]:
                continue
            if (teacher[a] and teacher[b] and can[a]==can[b]) or (free[a] and free[b]):
                result[count]=min(a,b)*n+max(a,b)
                count+=1
    return np.unique(result[:count])


NAMES=("reciprocal","reverse_rival","min_score","max_score","min_gap","max_gap",
       "copy_margin","mean_length","length_ratio","same_taxa","different_taxa",
       "shared_targets","agree_fraction","leader_jaccard","distance_rank_low","distance_rank_high",
       "inner_support","inner_conflict","outer_support","outer_conflict","score_ratio",
       "agreement_strength","competitor_strength","pair_rank_low","pair_rank_high")


@njit(cache=True)
def describe(keys,sp,h,lengths,lca):
    n=len(sp)
    result=np.empty((len(keys),25),np.float32)
    for t,key in enumerate(keys):
        a,b=key//n,key%n
        sa,sb=sp[a],sp[b]
        node=lca[sa,sb]
        i,j=rec._find(sp,h,a,sb),rec._find(sp,h,b,sa)
        x,y=i>=0 and h.target[i]==b,j>=0 and h.target[j]==a
        if not (x or y):
            raise ValueError("Not a directed HMM leader")
        f=h.score[i] if x else h.score[j]
        r=h.score[j] if y else h.score[i]
        ga=1.-h.runner_up[i]/h.score[i] if x else 0.
        gb=1.-h.runner_up[j]/h.score[j] if y else 0.
        aa,bb=rec._find(sp,h,a,sa),rec._find(sp,h,b,sb)
        ca=h.score[aa]/f if aa>=0 else 0.
        cb=h.score[bb]/r if bb>=0 else 0.
        same,different=rec._agreement(sp,h,a,b)
        overlap=agree=disagree=inner_a=inner_b=0
        strength=rival=0.
        p=h.offsets[a]
        for q in range(h.offsets[b],h.offsets[b+1]):
            v=h.target[q]
            s=sp[v]
            if s==sa or s==sb:
                continue
            while p<h.offsets[a+1] and sp[h.target[p]]<s:
                p+=1
            if p==h.offsets[a+1] or sp[h.target[p]]!=s:
                continue
            u=h.target[p]
            inner=lca[node,s]==node
            support=min(h.score[p]/f,h.score[q]/r)
            overlap+=1
            if u==v:
                agree+=1
                inner_a+=int(inner)
                strength+=support
            else:
                disagree+=1
                inner_b+=int(inner)
                rival+=support
        ranks=np.empty(2)
        locality=np.empty(2)
        for k in range(2):
            g=a if k==0 else b
            threshold=f if k==0 else r
            strict=rank=taxa=0
            for p in range(h.offsets[g],h.offsets[g+1]):
                species=sp[h.target[p]]
                if species==sa or species==sb:
                    continue
                taxa+=1
                rank+=int(h.score[p]>threshold)
                strict+=int(lca[node,species]==node)
            ranks[k]=rank/max(1,taxa)
            locality[k]=strict/max(1,taxa)
        union=(h.offsets[a+1]-h.offsets[a]+h.offsets[b+1]-h.offsets[b]-overlap)
        values=(1. if x and y else 0.,1. if (not x and i>=0) or (not y and j>=0) else 0.,min(f,r),max(f,r),
                min(ga,gb),max(ga,gb),1.-max(ca,cb),.5*(lengths[a]+lengths[b]),
                min(lengths[a],lengths[b])/max(1,max(lengths[a],lengths[b])),float(same),float(different),
                float(overlap),agree/max(1,overlap),overlap/max(1,union),min(locality[0],locality[1]),
                max(locality[0],locality[1]),float(inner_a),float(inner_b),float(agree-inner_a),
                float(disagree-inner_b),min(f,r)/max(f,r),strength/max(1,agree),rival/max(1,disagree),
                min(ranks[0],ranks[1]),max(ranks[0],ranks[1]))
        for z in range(25):
            result[t,z]=values[z]
    return result
