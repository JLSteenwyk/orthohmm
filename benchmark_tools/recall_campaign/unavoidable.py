"""R995. Separate necessary rejections from conflicts between optional edges."""
from collections import Counter
from functools import lru_cache

import numpy as np

import donor_pruning as graph


LOCK = "c219fd621fa36a6bc96a240f574be05a30570e427a5f4f118fcac40eb5e8cd1b"
RULES = ("envelope","symmetric","tiered")


def witnesses(old,possible,sp,allowed):
    """Other positive edges must be fixed; nonedges must be absent even if all offers stay."""
    @lru_cache(maxsize=8192)
    def adjacent(mask):
        outgoing,common = 0,-1
        while mask:
            bit = mask & -mask
            i = bit.bit_length()-1
            outgoing |= old[i]
            common &= possible[i]
            mask ^= bit
        return outgoing,common

    def conflict(x,y):
        left = old[x] & ~possible[y]
        right = old[y] & ~possible[x]
        if not (left or right):
            return 0
        # Outer edge: the fourth vertex touches neither endpoint. Central edge:
        # exclusive fixed neighbors on opposite sides have no possible link.
        a,overlap = adjacent(left)
        b,_ = adjacent(right)
        path = bool((a|b) & ~(possible[x]|possible[y]) or right & ~overlap)
        triple = bool(left & ~allowed(sp[x],sp[y]) or right & ~allowed(sp[y],sp[x]))
        return int(path) + 2*int(triple)
    return conflict


def withdraw(old,sp,pairs,indices,allowed,rule,tiers):
    rows = old.copy()
    active = list(indices)
    for i in active:
        x,y = pairs[i]
        if x==y or rows[x] & (1<<y):
            raise ValueError("Duplicate, self or mandatory edge")
        rows[x] |= 1<<y
        rows[y] |= 1<<x
    decisions = []
    while active:
        test = (witnesses(old,rows,sp,allowed) if rule=="envelope"
                else graph.judge(rows,sp,allowed))
        failed = [(i,k) for i in active if (k:=test(*pairs[i]))]
        if not failed:
            break
        if rule=="tiered":
            low = min(tiers[i] for i,_ in failed)
            failed = [(i,k) for i,k in failed if tiers[i]==low]
        gone = set()
        for i,k in failed:
            x,y = pairs[i]
            rows[x] ^= 1<<y
            rows[y] ^= 1<<x
            gone.add(i)
        decisions.append(failed)
        active = [i for i in active if i not in gone]
    return active,decisions


def levels(slots,evidence):
    tiers = np.zeros(len(slots),np.int8)
    prior = slots
    for k,name in enumerate(("clear","one","quartet"),1):
        use = evidence[name]
        if not np.array_equal(np.intersect1d(use,prior),use):
            raise ValueError("Support not nested")
        tiers[np.searchsorted(slots,use)] = k
        prior = use
    return tiers


def history(rounds,reasons,tiers):
    out = []
    for j,name in enumerate(RULES):
        n = len(tiers) if j==0 else int((rounds[0]==0).sum())
        use = (rounds[j]>0)
        counts = Counter(zip(rounds[j,use].tolist(),reasons[j,use].tolist(),strict=True))
        tier = Counter(zip(rounds[j,use].tolist(),tiers[use].tolist(),strict=True))
        for step in range(1,int(rounds[j].max(initial=0))+2):
            path,triple,both = (counts[step,k] for k in (1,2,3))
            weak,clear,one,quartet = (tier[step,k] for k in range(4))
            if path+triple+both!=weak+clear+one+quartet:
                raise ValueError("Tier counts")
            n -= path+triple+both
            out.append(dict(rule=name,step=step,path=path,triple=triple,both=both,
                            weak=weak,clear=clear,one=one,quartet=quartet,remaining=n))
        if n!=np.count_nonzero(rounds[j]==0):
            raise ValueError("Round history")
    return out


def select(a,sp,lca,slots,tiers):
    if (slots.dtype!=np.int64 or slots.ndim!=1 or np.any(slots[1:]<=slots[:-1])
            or tiers.shape!=slots.shape or tiers.dtype!=np.int8 or np.any((tiers<0)|(tiers>3))):
        raise ValueError("Invalid offers or support")
    rounds = np.full((len(RULES),len(slots)),-1,np.int32)
    reasons = np.zeros(rounds.shape,np.int8)
    for genes,old,index,new in graph.blocks(a,slots):
        fixed = graph.adjacency(len(genes),old.tolist())
        local = sp[genes].tolist()
        allowed = graph.masks(local,lca)
        support = tiers[index].tolist()
        pairs = new.tolist()
        available = list(range(len(index)))
        for j,rule in enumerate(RULES):
            left,steps = withdraw(fixed,local,pairs,available,allowed,rule,support)
            rounds[j,index[left]] = 0
            for t,changes in enumerate(steps,1):
                i,k = zip(*changes,strict=True)
                ids = index[list(i)]
                rounds[j,ids] = t
                reasons[j,ids] = k
            if j==0:
                available = left
    if (np.any(rounds[0]<0) or np.any((rounds[1:]<0)!=(rounds[0]>0)) or
            np.any((rounds>0)!=(reasons>0))):
        raise ValueError("Missing decisions")
    sets = {r:slots[rounds[j]==0] for j,r in enumerate(RULES)}
    return sets,rounds,reasons
