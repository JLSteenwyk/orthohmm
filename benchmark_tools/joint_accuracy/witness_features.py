"""J004: pair evidence from HMM rankings, disjoint anchors and taxon observations."""
from typing import NamedTuple
import math

import numpy as np
from numba import njit

from witness_graph import score


DIRECT = ("stronger","weaker","self_fraction","min_rival_gap","max_rival_gap",
          "weaker_rank_fraction","stronger_rank_fraction","own_min","own_max")
CONTEXT = ("one_seen","both_seen","same","same_margin","rivals","rival_margin",
           "two_copies","two_copies_peak","mutual_same","mutual_rivals","local_rate",
           "background","scaled_direct","excess","anchor_fraction")
OBSERVATION = ("p_low","p_high","p_both","opportunity","common_adjusted","same_adjusted",
               "two_copies_adjusted","rival_adjusted","missing_weight")
N_DIRECT = len(DIRECT)
N_CONTEXT = N_DIRECT+len(CONTEXT)
FIELDS = DIRECT+CONTEXT+OBSERVATION
SETS = {"direct":N_DIRECT, "context":N_CONTEXT, "observation":len(FIELDS)}


class Anchors(NamedTuple):
    representative: np.ndarray
    singletons: np.ndarray
    eligible: np.ndarray
    denom: np.ndarray
    observed: np.ndarray
    clock_n: np.ndarray
    clock_sum: np.ndarray


@njit(cache=True)
def _fraction(h,a,b,ab,ba):
    den = h.diag[a]*h.diag[b]
    if den<=0. or min(ab,ba)<=0.:
        return -1.
    return min(1.,math.sqrt(ab*ba/den))


@njit(cache=True)
def _deficit(h,a,b):
    f = _fraction(h,a,b,score(h,a,b),score(h,b,a))
    return -math.log(f) if f>0. else -1.


@njit(cache=True)
def anchors(h, group):
    n,k = group.max()+1,h.best.shape[1]
    # -1 absent, -2 multiple, nonnegative index if unique.
    rep = np.full((n,k),-1,np.int32)
    for i,g in enumerate(group):
        s = h.species[i]
        rep[g,s] = i if rep[g,s]==-1 else -2
    eligible = np.zeros((n,k),np.bool_)
    singletons = np.zeros(n,np.bool_)
    denom = np.zeros(k,np.int64)
    count = np.zeros(k,np.int64)
    clock_n = np.zeros((k,k),np.int64)
    clock_sum = np.zeros((k,k))
    for g in range(n):
        nt = 0
        dup = 0
        for t in range(k):
            nt+=int(rep[g,t]!=-1)
            dup+=int(rep[g,t]==-2)
        if nt<math.ceil(.65*(k-1)):
            continue
        for t in range(k):
            found = int(rep[g,t]!=-1)
            if nt-found>=math.ceil(.65*(k-1)) and dup==int(rep[g,t]==-2):
                eligible[g,t] = True
                denom[t]+=1
                count[t]+=found
        if dup or nt<math.ceil(.65*k):
            continue
        singletons[g] = True
        for t in range(k):
            i = rep[g,t]
            if i<0:
                continue
            for v in range(t):
                j = rep[g,v]
                if j<0:
                    continue
                obs = _deficit(h,i,j)
                if obs>=0.:
                    clock_n[t,v]+=1
                    clock_n[v,t]+=1
                    clock_sum[t,v]+=obs
                    clock_sum[v,t]+=obs
    return Anchors(rep,singletons,eligible,denom,count,clock_n,clock_sum)


@njit(cache=True)
def presence(bg,s,g,f):
    if g>f:
        g,f = f,g
    n = bg.denom[s]
    p = bg.observed[s]
    for i in range(2 if g!=f else 1):
        v = g if i==0 else f
        if bg.eligible[v,s]:
            n-=1
            p-=int(bg.representative[v,s]!=-1)
    return (p+.5)/(n+1) if n else -1.


@njit(cache=True)
def distance(h,bg,s,t,g,f):
    """Unrelated protein deficit for this species pair; not an evolutionary time."""
    n = bg.clock_n[s,t]
    if n<6:
        return -1.
    if g>f:
        g,f = f,g
    total = bg.clock_sum[s,t]
    for i in range(2 if g!=f else 1):
        v = g if i==0 else f
        if not bg.singletons[v]:
            continue
        a,b = bg.representative[v,s],bg.representative[v,t]
        if min(a,b)>=0:
            d = _deficit(h,a,b)
            if d>=0.:
                total-=d
                n-=1
    return max(0.,total/n) if n>=6 else -1.


@njit(cache=True)
def _gap(h,x,y,direct):
    s = h.species[y]
    top = h.top[x,s]
    rival = h.runner[x,s] if h.best[x,s]==y else top
    return (direct-rival)/top if top>0 else -1.


@njit(cache=True)
def _local(h,bg,x,y,g,f):
    t = h.species[y]
    baseline = distance(h,bg,h.species[x],t,g,f)
    if baseline<0.:
        return -1.
    d = _deficit(h,x,y)
    return min(10.,(d+.03)/(baseline+.03)) if d>=0. else -1.


@njit(cache=True)
def _features(h,bg,g,f,x,y,out):
    a,b = h.species[x],h.species[y]
    if a==b:
        raise ValueError("Cannot compare two genes of the same species")
    xy,yx = score(h,x,y),score(h,y,x)
    gx,gy = _gap(h,x,y,xy),_gap(h,y,x,yx)
    rx = xy/h.top[x,b] if h.top[x,b]>0. else 0.
    ry = yx/h.top[y,a] if h.top[y,a]>0. else 0.
    ownx,owny = h.top[x,a],h.top[y,b]
    out[0],out[1] = max(xy,yx),min(xy,yx)
    out[2] = _fraction(h,x,y,xy,yx)
    out[3],out[4] = min(gx,gy),max(gx,gy)
    out[5],out[6] = min(rx,ry),max(rx,ry)
    out[7],out[8] = min(ownx,owny),max(ownx,owny)

    one = both = same = diff = two = mutual_same = mutual_diff = 0
    hsame = hrival = peak = 0.
    rate = 0.
    usable = 0
    opportunity = common = agree = rival = loss = duplicated = 0.
    represented = 0
    k = h.best.shape[1]
    for t in range(k):
        if t==a or t==b:
            continue
        p = presence(bg,t,g,f)
        if p>=0.:
            represented+=1
            opportunity+=p
        u,v = h.best[x,t],h.best[y,t]
        if u<0 and v<0:
            if p>=0.:
                loss+=p
            continue
        one+=1
        if min(u,v)<0:
            continue
        both+=1
        i,j = _local(h,bg,x,u,g,f),_local(h,bg,y,v,g,f)
        # Add both rates in one expression to avoid a query-order dependency.
        rate+=max(i,0.)+max(j,0.)
        usable+=int(i>=0.)+int(j>=0.)
        mutual = h.best[u,a]==x and h.best[v,b]==y
        margin = 1.-max(h.runner[x,t]/h.top[x,t], h.runner[y,t]/h.top[y,t])
        common+=max(p,0.)
        if u==v:
            same+=1
            mutual_same+=int(mutual)
            hsame+=margin
            agree+=max(p,0.)*margin
        else:
            diff+=1
            mutual_diff+=int(mutual)
            hrival+=margin
            rival+=max(p,0.)*margin
            # Two disjoint reciprocal paths dominate both a crossed assignment
            # and within-species similarity. Tied paths never count as witnesses.
            direct = h.top[x,t]*h.top[y,t]
            alt = max(score(h,x,v)*score(h,y,u),
                      max(xy,yx)*max(score(h,u,v),score(h,v,u)))
            if mutual and direct>alt:
                two+=1
                peak = max(peak,1.-alt/direct)
                duplicated+=max(p,0.)**2
    partners = max(1,k-2)
    denom = max(1,both)
    local = rate/usable if usable else -1.
    base = distance(h,bg,a,b,g,f)
    direct_rate = _local(h,bg,x,y,g,f)
    out[9],out[10] = one/partners,both/partners
    out[11],out[12] = same/denom,hsame/denom
    out[13],out[14] = diff/denom,hrival/denom
    out[15],out[16] = two/denom,peak
    out[17],out[18] = mutual_same/denom,mutual_diff/denom
    out[19],out[20],out[21] = local,base,direct_rate
    out[22] = direct_rate/local if local>0 and direct_rate>=0 else -1.
    out[23] = usable/(2*partners)
    px,py = presence(bg,a,g,f),presence(bg,b,g,f)
    out[24],out[25] = min(px,py),max(px,py)
    out[26] = px*py if min(px,py)>=0. else -1.
    out[27] = opportunity/represented if represented else -1.
    out[28] = common/opportunity if opportunity>0 else -1.
    out[29] = agree/common if common>0 else -1.
    out[30] = duplicated/common if common>0 else -1.
    out[31] = rival/common if common>0 else -1.
    out[32] = loss/opportunity if opportunity>0 else -1.


@njit(cache=True)
def features(h,bg,groups,x,y):
    if len(x)!=len(y):
        raise ValueError("Unpaired inputs")
    data = np.empty((len(x),len(FIELDS)),np.float32)
    for i in range(len(x)):
        a,b = x[i],y[i]
        _features(h,bg,groups[a],groups[b],a,b,data[i])
    return data
