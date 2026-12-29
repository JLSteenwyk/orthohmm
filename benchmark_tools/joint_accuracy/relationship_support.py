"""J037. Evidence from predicted relationships on observed, complete scopes."""
import numpy as np
from numba import njit

import profile_contrast as profile
import residual_logic as logic


EVENTS = ("gene_tree","speciation","duplication","uncertain")
SUMMARY = ("coverage","multi_fraction","support_fraction","conflict_fraction",
           "support_mean","support_max","conflict_mean","conflict_max",
           "margin","common_mean","common_max","difference_mean","difference_max",
           "separate_mean","separate_max")
COMPETITION = ("rival_low","rival_high","gap_low","gap_high")
DIRECT = ("fitted","prior_link","prior_membership")
RELATIONS = {m:DIRECT+(EVENTS if m=="phy" else ())+COMPETITION+
             tuple(prefix+"_"+stat for prefix in
                   (("inner","outer") if m=="phy" else ("all",)) for stat in SUMMARY)
             for m in ("seq","phy")}
FIELDS = {m:cols+tuple("raw_"+name for name in profile.FIELDS[m])
          for m,cols in RELATIONS.items()}
SETS = {m:dict(relational=len(RELATIONS[m]),combined=len(names)) for m,names in FIELDS.items()}


@njit(cache=True)
def _evidence(u,v,side):
    # -1: z a fellow species in Seq. 0: outgroup. 1,2: on x,y side.
    a,b = max(0.,2.*u-1.),max(0.,2.*v-1.)
    c,d = max(0.,1.-2.*u),max(0.,1.-2.*v)
    if side==0:
        return 0.,max(a*d,b*c)
    if side==1:
        return a*b,a*d
    if side==2:
        return a*b,b*c
    return a*b,max(a*d,b*c)


@njit(cache=True)
def _rival(p,genes,start,sp,x,y):
    alt = -1.
    for k in range(start[sp[x]],start[sp[x]+1]):
        z = genes[k]
        if z!=x:
            alt = max(alt,p[z,y])
    return alt


@njit(cache=True)
def _calculate(p,genes,start,sp,x,y,levels):
    phy = len(levels)>0
    n = 2 if phy else 1
    out = np.full((len(x),len(COMPETITION)+n*len(SUMMARY)),-1.,np.float32)
    counts = np.zeros((n,2),np.int32)
    tmp = np.zeros((n,len(SUMMARY)))
    for i in range(len(x)):
        a,b = x[i],y[i]
        s,t = sp[a],sp[b]
        r = _rival(p,genes,start,sp,a,b)
        q = _rival(p,genes,start,sp,b,a)
        out[i,0],out[i,1] = min(r,q),max(r,q)
        if max(r,q)>=0.:
            out[i,2] = p[a,b]-max(r,q)
        if min(r,q)>=0.:
            out[i,3] = p[a,b]-min(r,q)
        counts[:,:] = 0
        tmp[:,:] = 0.
        for u in range(len(start)-1):
            if u==s or u==t:
                continue
            side = -1
            if phy:
                split = levels[s,t]
                if levels[s,u]<split:
                    side = 1
                elif levels[t,u]<split:
                    side = 2
                else:
                    side = 0
            h = int(side==0)
            counts[h,0]+=1
            lo,hi = start[u],start[u+1]
            if lo==hi:
                continue
            counts[h,1]+=1
            pos = neg = left = right = common = dist = 0.
            for j in range(lo,hi):
                z = genes[j]
                v,w = p[a,z],p[b,z]
                support,conflict = _evidence(v,w,side)
                pos = max(pos,support)
                neg = max(neg,conflict)
                left = max(left,v)
                right = max(right,w)
                common = max(common,min(v,w))
                dist = max(dist,abs(v-w))
            # One contribution per represented taxon, not per copy.
            sep = min(left,right)-common
            tmp[h,1]+=int(hi-lo>1)
            tmp[h,2]+=int(pos>0.)
            tmp[h,3]+=int(neg>0.)
            tmp[h,4]+=pos
            tmp[h,5] = max(tmp[h,5],pos)
            tmp[h,6]+=neg
            tmp[h,7] = max(tmp[h,7],neg)
            tmp[h,8]+=pos-neg
            tmp[h,9]+=common
            tmp[h,10] = max(tmp[h,10],common)
            tmp[h,11]+=dist
            tmp[h,12] = max(tmp[h,12],dist)
            tmp[h,13]+=sep
            tmp[h,14] = max(tmp[h,14],sep)
        for h in range(n):
            offset = len(COMPETITION)+h*len(SUMMARY)
            total,observed = counts[h,0],counts[h,1]
            if total:
                out[i,offset] = observed/total
            if observed:
                for j in range(1,len(SUMMARY)):
                    if j in (5,7,10,12,14):
                        out[i,offset+j] = tmp[h,j]
                    else:
                        out[i,offset+j] = tmp[h,j]/observed
    return out


def block(sp,x,y,p,levels,taxa):
    n = len(sp)
    if (not n or n>profile.assignment.LIMIT or taxa<2 or np.any(sp<0) or np.any(sp>=taxa)
            or x.ndim!=1 or x.shape!=y.shape or p.shape!=x.shape or
            np.any(x<0) or np.any(y<0) or np.any(x>=n) or np.any(y>=n) or
            np.any(sp[x]==sp[y]) or not np.all((p>=0.)&(p<=1.))
            or levels.shape not in ((0,0),(taxa,taxa))):
        raise ValueError("Invalid third-species input")
    matrix = np.full((n,n),-1.)
    matrix[x,y] = matrix[y,x] = p
    size = np.bincount(sp,minlength=taxa)
    if n*n-size@size!=2*len(x) or np.count_nonzero(matrix>=0.)!=2*len(x):
        raise ValueError("Missing or duplicated pairs")
    order = np.argsort(sp,kind="stable")
    return _calculate(matrix,order,np.r_[0,size.cumsum()],sp,x,y,levels)


def evidence(mode,taxa,sp,blocks,called,guide,z,p,check=False):
    if (mode not in SETS or (mode=="phy")!=bool(guide)
            or z.shape!=(len(p),len(profile.FIELDS[mode])) or called.shape!=p.shape
            or not np.isfinite(z).all()):
        raise ValueError("Unexpected training input")
    levels = logic.split_levels(*guide) if guide else np.empty((0,0),np.int32)
    cols = profile.FIELDS[mode]
    direct = [p,called,z[:,cols.index("prior_group")]]
    if mode=="phy":
        direct.extend(z[:,cols.index(k)] for k in EVENTS)
    out = np.full((len(p),len(RELATIONS[mode])-len(direct)),np.nan,np.float32)
    for b in blocks:
        i = b.index
        local = block(sp[b.members],b.x,b.y,p[i],levels,taxa)
        if check and not np.array_equal(local,block(sp[b.members],b.y,b.x,p[i],levels,taxa)):
            raise ValueError("Asymmetric witness evidence")
        out[i] = local
    if not np.isfinite(out).all():
        raise ValueError("Uncovered observations")
    return np.column_stack((*direct,out,z)).astype(np.float32,copy=False)
