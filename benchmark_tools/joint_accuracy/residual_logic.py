"""J035. Characterize residuals of a fixed treatment, never select a variant."""
import numpy as np
from numba import njit

import ancestry_check as ancestry
import ancestry_opt as opt
import ancestry_propose as assignment
from joint_effects import member


CAUSES = ("membership","replaced","retained","inertia","score")
ORDER = ("compatible_higher","compatible_tied","compatible_lower","incompatible")


def causes(prior,changed,truth,target,after,scores,choice):
    """Attribute pair disagreements, not all negatives or inference stage runtimes."""
    wrong = after!=truth
    w = opt.affinity(scores,prior,choice["t"],choice["b"])
    u = opt.affinity(scores,prior,.5,0.)
    favors = np.where(target,w>0,w<0)
    toward = np.where(target,u>0,u<0)
    labels = np.select([target==after,favors&changed,favors,toward],np.arange(4),default=4)
    if np.any(truth&~target):
        raise ValueError("A true pair cannot cross the founding duplication")
    return np.where(wrong,labels,-1),w


def split_levels(left,right):
    n = len(left)+1
    taxa = {i:[i] for i in range(n)}
    out = np.full((n,n),-1,np.int32)
    for k,(a,b) in enumerate(zip(left,right,strict=True)):
        i,j = taxa.pop(a),taxa.pop(b)
        out[np.ix_(i,j)] = out[np.ix_(j,i)] = n+k
        taxa[n+k] = i+j
    if (len(taxa)!=1 or np.count_nonzero(out>=0)!=n*(n-1)
            or not np.array_equal(out,out.T)):
        raise ValueError("Guide lacks a unique split")
    return out


@njit(cache=True)
def feasibility(n,x,y,level,truth):
    # At each speciation, contract the positive links before checking every
    # forbidden product. Earlier negatives stay inside one child of later splits.
    order = np.argsort(level)
    label = np.arange(n,dtype=np.int32)
    i = 0
    while i<len(order):
        j = i
        while j<len(order) and level[order[i]]==level[order[j]]:
            k = order[j]
            if truth[k]:
                a,b = label[x[k]],label[y[k]]
                if a!=b:
                    for g in range(n):
                        if label[g]==b:
                            label[g] = a
            j+=1
        for pos in range(i,j):
            k = order[pos]
            if (label[x[k]]==label[y[k]])!=truth[k]:
                return False,label
        i = j
    return True,label


def compatible(sp,guide,levels,block,target):
    if not guide:
        return True
    x,y = block.x,block.y
    split = levels[sp[x],sp[y]]
    if (split<0).any():
        raise ValueError("Within-taxon intervention")
    good,roots = feasibility(len(sp),x,y,split,target)
    if good:
        ancestry.witness(sp,guide,x,y,np.where(target,split,-1),roots)
    return good


def objective(d,target,after,weight):
    levels = split_levels(*d.guide) if d.guide else None
    index = np.full(len(target),-1,np.int8)
    decisions = np.zeros((4,3),np.int64)
    for block in assignment.prepare(d,"linked"):
        i = block.index
        wanted,actual = target[i],after[i]
        gap = int(weight[i[wanted]].sum()-weight[i[actual]].sum())
        good = compatible(d.sp[block.members],d.guide,levels,block,wanted)
        tag = (0 if gap>0 else 1 if gap==0 else 2) if good else 3
        index[i] = tag
        errors = int((actual!=wanted).sum())
        decisions[tag]+=np.asarray([1,int(errors>0),errors])
    if np.any(index<0) or decisions[:,2].sum()!=int(np.sum(target!=after)):
        raise ValueError("Incomplete objective comparison")
    return index,decisions


def diagnose(obs,p,events,choice,expected):
    d = obs.design
    data = d.code()
    prior = member(data,obs.calls)
    truth = member(data,obs.truth)
    if not np.array_equal(prior,d.called):
        raise ValueError("Altered R138 calls")
    target = obs.founder if d.mode=="seq" else truth
    changed = events!=-2
    after = np.where(changed,events>=0,prior)
    cause,weights = causes(prior,changed,truth,target,after,p,choice)
    score,blocks = objective(d,target,after,weights)
    detail = []
    for label,wanted,baseline in (("fp",False,obs.status["fp"]),("fn",True,obs.status["fn"])):
        relevant = truth==wanted
        old_error = relevant&(prior!=truth)
        final_error = relevant&(after!=truth)
        outside = int(baseline-old_error.sum())
        if (outside<0 or outside+final_error.sum()!=int(expected[label])
                or np.sum((cause>=0)&relevant)!=final_error.sum()):
            raise ValueError("Residual counts differ")
        direction = "added_fp" if label=="fp" else "lost_tp"
        correction = "removed_fp" if label=="fp" else "added_tp"
        new = final_error&~old_error
        if np.sum(new)!=int(expected[direction]) or np.sum(old_error&~final_error)!=int(expected[correction]):
            raise ValueError("Edit counts changed")
        detail.append(dict(error=label,reason="outside",objective="outside",residual=outside,created=0))
        joint = 4*cause+score
        for k,total in enumerate(np.bincount(joint[final_error],minlength=20)):
            if total:
                detail.append(dict(error=label,reason=CAUSES[k//4],objective=ORDER[k%4],
                    residual=int(total),created=int(np.sum(new&(joint==k)))))
    return detail,[dict(objective=key,scopes=int(x),imperfect=int(y),target_errors=int(z))
                   for key,(x,y,z) in zip(ORDER,blocks,strict=True)]
