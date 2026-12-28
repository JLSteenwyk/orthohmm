"""J010. Verify an event witness by induced clade connectivity, not solver weights."""
from collections import defaultdict
from itertools import product

import numpy as np


def witness(sp,guide,x,y,events,group):
    # At each guide split, the inferred cross-side graph on connected
    # daughter units must be a union of complete two-sided components.
    # Unpaired units survive at this split. This verifies new histories
    # only; it does not assert that the unchanged raw guide was correct.
    left,right = guide
    n = len(left)+1
    seen = set()
    called = {(int(a),int(b)):int(e) for a,b,e in zip(x,y,events) if e>=0}
    families = {i:[] for i in range(n)}
    for i,v in enumerate(sp):
        families[v].append(i)
    component = [{i} for i in range(len(sp))]
    for k,(a,b) in enumerate(zip(left,right)):
        v = n+k
        aa,bb = families.pop(a),families.pop(b)
        families[v] = aa+bb
        if not aa or not bb:
            continue
        for i,j in product(aa,bb):
            p = (min(i,j),max(i,j))
            if p in called:
                if called[p]!=v:
                    raise ValueError("Speciation at the wrong guide split")
                seen.add(p)
                if component[i] is not component[j]:
                    first,second = component[i],component[j]
                    if len(first)<len(second):
                        first,second = second,first
                    first.update(second)
                    for g in second:
                        component[g] = first
        for i,j in product(aa,bb):
            if (component[i] is component[j])!=((min(i,j),max(i,j)) in called):
                raise ValueError("Incomplete speciation product")
    if seen!=called.keys():
        raise ValueError("Call outside species guide")
    lookup = defaultdict(set)
    for k,g in enumerate(group):
        lookup[g].add(k)
    if any(component[i]!=lookup[g] for i,g in enumerate(group)):
        raise ValueError("Proposed roots differ from the event history")


def verify(d,blocks,groups,events):
    if (groups.shape!=d.group.shape or events.shape!=d.called.shape or (events<-2).any() or
            groups.min()<0 or groups.max()>=2*len(groups)):
        raise ValueError("Malformed proposed partition")
    changed = np.zeros_like(events,dtype=np.bool_)
    active = np.zeros_like(groups,dtype=np.bool_)
    n = len(groups)
    count = 0
    for block in blocks:
        m,idx,x,y = block.members,block.index,block.x,block.y
        proposed = events[idx]
        if (proposed==-2).all():
            continue
        if (proposed==-2).any() or np.array_equal(proposed>=0,d.called[idx]):
            raise ValueError("Incomplete or unchanged replacement")
        result = groups[m]
        if not np.isin(result,n+m).all():
            raise ValueError("Cross-block label")
        active[m] = True
        changed[idx] = True
        count+=1
        if d.mode=="phy":
            witness(d.sp[m],d.guide,x,y,proposed,result)
        elif (not np.array_equal(result[x]==result[y],proposed>=0) or
                 (proposed>0).any()):
            raise ValueError("Seq pair differs from membership")
    if np.any((events!=-2)!=changed) or not np.array_equal(groups[~active],d.group[~active]):
        raise ValueError("Modification outside an accepted block")
    return count
