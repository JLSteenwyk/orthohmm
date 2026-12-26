"""Evaluate conflicts between duplicate components before accepting new joins."""
import numpy as np
from numba import njit
from orthohmm.family_recovery import composition


@njit(cache=True)
def evidence(g,joined,sp,h,active,parent,child):
    # A vote is a query by absent taxon. Distinguish a winner in the
    # proposed partner from evidence that links to a different copy.
    count=np.zeros((len(parent),7),np.int64)
    for q in range(len(g)):
        if not active[q]:
            continue
        node=joined[q]
        for i in range(h.offsets[q],h.offsets[q+1]):
            b=h.target[i]
            taxon=sp[b]
            word=taxon//64
            bit=np.uint64(1)<<np.uint64(taxon%64)
            if not parent[node,word]&bit:
                continue
            adopted=not (child[g[q],word]&bit)
            outside=joined[b]!=node
            decisive=h.runner_up[i] <= .85*h.score[i]
            if adopted:
                count[node,0]+=1
                if outside:
                    count[node,1]+=1
                    if decisive:
                        count[node,2]+=1
                else:
                    count[node,3]+=decisive
            elif outside and taxon==sp[q]:
                count[node,4]+=1
            elif outside and decisive:
                count[node,5]+=1
            elif not outside and taxon!=sp[q]:
                count[node,6]+=1
    return count


def features(g,joined,active,sp,h):
    n=len(g)
    cs,ct,cm=composition(g,sp)
    ps,pt,pm=composition(joined,sp)
    changed=(cs[g]!=ps[joined])&~active
    i=np.flatnonzero(changed)
    if len(i) and (np.any(cs[g[i]]>ps[joined[i]]) or
                   np.any((ps[joined[i]]-pt[joined[i]])<(cs[g[i]]-ct[g[i]]))):
        raise ValueError("Not a disjoint union")
    # Number of original fragments containing multiple same-species copies.
    _,starts=np.unique(g[i],return_index=True)
    c=i[starts]
    duplicate=cs[g[c]]>ct[g[c]]
    d=np.bincount(joined[c[duplicate]],minlength=len(ps))
    v=evidence(g,joined,sp,h,changed,pm,cm)
    return changed,d,v


def alternatives(g,joined,active,sp,h):
    changed,d,v=features(g,joined,active,sp,h)
    all_votes,external,decisive,internal,same,other,native=v.T
    paired=d>=2
    multi=d>0
    against=decisive>0
    divided=2*external>=all_votes
    shadow=same>0
    contests=other>0
    choices={
        "unrestricted":np.zeros(len(d),bool),
        "two_multicopy":paired,
        "any_multicopy":multi,
        "winner_conflict":against,
        "outvoted":divided,
        "local_competitor":shadow,
        "copy_or_conflict":paired|against,
        "multiple_opponents":paired&(against|shadow|contests),
        "copy_and_conflict":multi&against,
        "copy_and_rival":multi&shadow,
        "copy_and_weak":multi&(internal<=1),
        "weak_shadow":shadow&(internal<=1),
        "single_support":internal<=1,
        "copy_or_shadow":paired|(shadow&(internal<=1)),
        "copy_or_disputed":paired|(against&divided),
        "copy_or_mixed":paired|(against&shadow),
        "outcompeted":(external>0)&(external>=internal),
        "copy_or_outcompeted":paired|((external>0)&(external>=internal)),
        "weak_or_conflicting":(internal<=1)&(against|shadow),
        "weak_or_copy":paired|((internal<=1)&(against|shadow)),
    }
    for name,veto in choices.items():
        yield name,np.where(changed&veto[joined],g,joined)
