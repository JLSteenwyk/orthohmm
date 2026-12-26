"""Vectorized startup path when both observed hits and gene-by-species slots are bounded."""
import numpy as np

from orthohmm.recovery_evidence import Leaders, Links


def ranked(sp,hits,supplement):
    n=len(sp)
    width=int(sp.max())+1
    arrays=[np.asarray(a) for a in hits] if supplement is None else [
        np.concatenate((a,b)) for a,b in zip(hits,supplement)]
    q,t,s=arrays
    if (q.ndim!=1 or q.shape!=t.shape or q.shape!=s.shape or
            (len(q) and (q.dtype.kind not in "iu" or t.dtype.kind not in "iu"))
            or max(q.max(initial=0),t.max(initial=0))>=n or
            min(q.min(initial=0),t.min(initial=0))<0 or not np.isfinite(s).all()):
        raise ValueError("Invalid recovery hits")
    use=(q!=t)&(s>0)
    target=t[use].astype(np.int32,copy=False)
    score=s[use].astype(np.float64,copy=False)
    key=q[use].astype(np.int32,copy=False)*width+sp[target]
    best=np.zeros(n*width)
    np.maximum.at(best,key,score)
    win=score==best[key]
    first=np.full(n*width,len(key),np.int32)
    np.minimum.at(first,key[win],np.flatnonzero(win).astype(np.int32))
    runner=np.zeros_like(best)
    distinct=target!=target[first[key]]
    if np.any(~distinct&~win):
        raise ValueError("Inconsistent score for repeated HMM hit")
    np.maximum.at(runner,key[distinct],score[distinct])
    used=best>0
    counts=used.reshape(n,width).sum(axis=1)
    return Leaders(np.r_[np.int64(0),np.cumsum(counts,dtype=np.int64)],target[first[used]],
                   best[used],runner[used])


def links(sp,h,groups,split,mask):
    width=int(sp.max())+1
    q=np.repeat(np.arange(len(sp),dtype=np.int32),np.diff(h.offsets))
    t=h.target
    index=np.full((len(sp),width),-1,np.int32)
    index[q,sp[t]]=np.arange(len(t),dtype=np.int32)
    i=np.flatnonzero((groups[q]!=groups[t])&(sp[q]!=sp[t]))
    a,b=q[i],t[i]
    j=index[b,sp[a]]
    island=split[a]|split[b]
    allowed=np.where(island,split[a]&split[b]&(a<b)&(j>=0),
                     ~np.any(mask[groups[a]]&mask[groups[b]],axis=1))
    allowed&=(j<0)|((a<b)&(t[j]==a))
    i,j,a,b,island=(v[allowed] for v in (i,j,a,b,island))
    best=h.score[i]
    other=np.where(j<0,best,h.score[j])
    gap=1.-np.maximum(h.runner_up[i]/best,np.where(j<0,0.,h.runner_up[j]/other))
    own_a=index[a,sp[a]]
    own_b=index[b,sp[b]]
    margin=1.-np.maximum(np.where(own_a<0,0.,h.score[own_a]/best),
                         np.where(own_b<0,0.,h.score[own_b]/other))
    level=np.minimum(best,other)
    active=~island
    out=Links(a[active],b[active],level[active],gap[active],margin[active],j[active]>=0)
    return out,(a[island],b[island],np.column_stack((level[island],gap[island],margin[island]))),index


def collect(sp,h,groups,previous,sizes,masks):
    split=(sizes[groups]==1)&(np.bincount(previous)[previous]>1)
    out,(a,b,data),index=links(sp,h,groups,split,masks)
    retained=previous[a]==previous[b]
    a,b=a[retained],b[retained]
    result=np.zeros((len(a),5))
    result[:,:3]=data[retained]
    for start in range(0,len(a),1024):
        s=slice(start,start+1024)
        x,y=a[s],b[s]
        i,j=index[x],index[y]
        taxon=np.arange(index.shape[1])
        shared=(i>=0)&(j>=0)&(taxon!=sp[x,None])&(taxon!=sp[y,None])
        agree=h.target[i]==h.target[j]
        conflict=(~agree)&(h.score[i]>1.05*h.runner_up[i])&(h.score[j]>1.05*h.runner_up[j])
        result[s,3]=(shared&agree).sum(axis=1)
        result[s,4]=(shared&conflict).sum(axis=1)
    return out,(a,b,result)
