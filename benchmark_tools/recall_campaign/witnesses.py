"""R029-030. Test for evidence of an earlier duplication across third species."""
import numpy as np
from numba import njit

from bridge import leaders


@njit(cache=True)
def supported(keys,sp,first,second,winner):
    n=len(sp)
    # Columns for number of agreements, disagreements, reciprocal disagreements,
    # close reciprocal disagreements at each minimum separation from runner-up.
    levels=(0.,.05,.15,.30)
    out=np.zeros((len(keys),len(levels),4),np.int16)
    best=np.zeros((len(keys),3),np.float32)
    for i in range(len(keys)):
        a=keys[i]//n
        b=keys[i]%n
        sa=sp[a]
        sb=sp[b]
        gap=1.
        count=0
        peak=0.
        if winner[a,sb]==b:
            gap=min(gap,1-second[a,sb]/first[a,sb])
            peak=max(peak,first[a,sb])
            count+=1
        if winner[b,sa]==a:
            gap=min(gap,1-second[b,sa]/first[b,sa])
            peak=max(peak,first[b,sa])
            count+=1
        best[i,0]=count
        best[i,1]=gap if count else -1.
        best[i,2]=peak-max(first[a,sa],first[b,sb])
        for t in range(winner.shape[1]):
            if t==sa or t==sb:
                continue
            u,v=winner[a,t],winner[b,t]
            if u<0 or v<0:
                continue
            margin=1.-max(second[a,t]/first[a,t],second[b,t]/first[b,t])
            if margin<=0.:
                continue
            rec=u!=v and winner[u,sa]==a and winner[v,sb]==b
            if rec:
                reciprocal=min(margin,1.-max(second[u,sa]/first[u,sa],second[v,sb]/first[v,sb]))
            for j in range(4):
                floor=levels[j]
                if margin<=floor:
                    break
                out[i,j,int(u!=v)]+=1
                if rec and reciprocal>floor:
                    out[i,j,2]+=1
                    if min(first[a,t],first[b,t])>max(first[a,sb],first[b,sa]):
                        out[i,j,3]+=1
    return out,best


def compute(keys,sp,hits):
    if sp.max()>=32767:
        raise ValueError("Too many species for int16")
    f,s,w,_,_=leaders(sp,sp,hits)
    return supported(keys,sp,f,s,w)


def vetoes(counts,best,low):
    for i,gap in enumerate((0,5,15,30)):
        same,conflict,double,closer=counts[:,i].T
        for j,(name,evidence) in enumerate((("conflict",conflict),("double",double),("closer",closer))):
            for k in (1,2,3):
                stem=f"{name}_{gap}_{k}"
                veto=evidence>=k
                yield stem,veto
                yield stem+"_isolated",veto&(same==0)
                yield stem+"_excess",veto&(evidence>same)
                yield stem+"_uncertain",veto&low
                yield stem+"_weak",veto&(best[:,0]<2)


def accept(counts,best,high):
    for i,gap in enumerate((0,5,15,30)):
        same,conflict,double,closer=counts[:,i].T
        for k,rule in (("all",np.ones(len(best),bool)),("one",best[:,0]>=1),
                       ("both",best[:,0]==2),("unique",(best[:,0]==2)&(best[:,1]>=gap*.01)),
                       ("specific",(best[:,0]==2)&(best[:,1]>=gap*.01)&(best[:,2]>=0.))):
            stem=f"{k}_{gap}"
            yield stem,rule
            yield stem+"_supported",rule&(same>=2)
            yield stem+"_corroborated",rule&(same>=2)&(double==0)
            yield stem+"_dominant",rule&(same>conflict)&(same>=1)
            yield stem+"_consistent",rule&(conflict==0)
            yield stem+"_parallel",rule&(double==0)
            yield stem+"_strong",rule&high&(double==0)
            yield stem+"_inferred",rule&(high|(same>=2))&(double==0)
