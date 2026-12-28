"""R1000. Close only paths forced by supported new calls, bounded by a feasible upper graph."""
from functools import lru_cache

import numpy as np

import donor_pruning as graph
from relation_paths import modules, vertices


LOCK = "985f84be1dbffb893c4626b11a7773bb44847af8114c173c716f62d377266dde"
SOURCES = ("clear","one","quartet")
RULES = ("seeds","closure","structural","supported","third","dispersed")


def centers(sp,lca):
    taxa = {}
    for i,t in enumerate(sp):
        taxa[t] = taxa.get(t,0) | (1<<i)

    @lru_cache(maxsize=None)
    def inside(node):
        return sum(bits for t,bits in taxa.items() if lca[node,t]==node)
    return inside


def implications(old,upper,active,sp,lca,inside):
    @lru_cache(maxsize=4096)
    def adjacent(genes):
        group,common = 0,-1
        for z in vertices(genes):
            group |= active[z]
            common &= upper[z]
        return group,common

    def forced(x,y):
        common = active[x] & active[y]
        # Missing x-y would require that their common ancestor excludes the center.
        new = common & ~(old[x]&old[y])
        triple = bool(new & inside(lca[sp[x],sp[y]]))
        # An induced path spanning x and y has no alternative chord if the
        # other two nonedges are absent even in the upper graph.
        left = active[x] & ~upper[y]
        right = active[y] & ~upper[x]
        outer = bool(left and right and (adjacent(left)[0] & right))
        short = bool(common and ((left|right) & ~adjacent(common)[1]))
        return int(triple)+2*int(outer)+4*int(short)
    return forced


def mark(rows,x,y):
    if x==y or rows[x] & (1<<y):
        raise ValueError("Non-novel edge")
    rows[x] |= 1<<y
    rows[y] |= 1<<x


def local(sp,lca,fixed,offers,seeds,opposed):
    old = graph.adjacency(len(sp),fixed)
    if next(modules(old),None) is not None:
        raise ValueError("Old calls induce a four-vertex path")
    upper = old.copy()
    active = old.copy()
    step = np.full(len(offers),-1,np.int32)
    why = np.zeros(len(offers),np.int8)
    for i,(x,y) in enumerate(offers):
        mark(upper,x,y)
        if seeds[i]:
            mark(active,x,y)
            step[i] = 0
    allowed = graph.masks(sp,lca)
    valid = graph.judge(upper,sp,allowed)
    if any(valid(x,y) for x,y in offers):
        raise ValueError("Upper graph violates constraints")
    inside = centers(sp,lca)
    pending = np.flatnonzero(~seeds).tolist()
    j = 0
    while pending:
        need = implications(old,upper,active,sp,lca,inside)
        changes = [(i,k) for i in pending if (k:=need(*offers[i]))]
        if not changes:
            break
        j += 1
        for i,k in changes:
            mark(active,*offers[i])
            step[i],why[i] = j,k
        pending = [i for i in pending if step[i]<0]
    # Withhold complete connected components, not all old groups in a block.
    test = graph.judge(active,sp,allowed)
    tags = [0]*len(sp)
    used = np.flatnonzero(step>=0).tolist()
    for i in used:
        x,y = offers[i]
        missing = test(x,y)
        if missing & 2:
            raise ValueError("Unclosed triple")
        tags[x] |= missing | (2*int(opposed[i]))
    todo = (1<<len(sp))-1
    while todo:
        reached = front = todo & -todo
        flags = 0
        while front:
            bit = front & -front
            x = bit.bit_length()-1
            flags |= tags[x]
            new = active[x] & ~reached
            front = (front^bit)|new
            reached |= new
        for x in vertices(reached):
            tags[x] = flags
        todo ^= reached
    veto = np.zeros(len(step),np.int8)
    for i in used:
        veto[i] = tags[offers[i][0]]
    return step,why,veto


def decode(calls,steps,veto):
    full = steps>=0
    return dict(seeds=calls[steps[0]==0],closure=calls[full[0]],
                structural=calls[full[0]&((veto[0]&1)==0)],
                **{k:calls[full[i]&(veto[i]==0)] for i,k in enumerate(RULES[3:])})


def inventory(steps,why,veto):
    if (steps.shape!=why.shape or why.shape!=veto.shape or steps.shape[0]!=3
            or np.any(steps<-1) or np.any((steps>0)!=(why>0))
            or np.any((veto<0)|(veto>3)|((steps<0)&(veto!=0)))
            or np.any((steps[1:]>=0)&(steps[:-1]<0))):
        raise ValueError("Invalid consequences")
    log = []
    for s,key in enumerate(SOURCES):
        for j in range(max(0,int(steps[s].max(initial=0)))+1):
            mask = steps[s]==j
            reasons = np.bincount(why[s,mask],minlength=8)
            counts = np.bincount(veto[s,mask],minlength=4)
            if (len(reasons)!=8 or (j and (not mask.any() or reasons[0]))
                    or (j==0 and reasons[0]!=mask.sum())):
                raise ValueError("Invalid step or witness")
            log.append(dict(source=key,step=j,chosen=int(mask.sum()),kept=counts[0],paths=counts[1],
                            opposed=counts[2],both=counts[3],
                            **{"cause_"+str(i):v for i,v in enumerate(reasons)}))
    return log


def compute(a,sp,lca,calls,seeds,opposed):
    if (calls.ndim!=1 or np.any(calls[1:]<=calls[:-1]) or seeds.shape!=(3,len(calls))
            or opposed.shape!=calls.shape or seeds.dtype!=bool or opposed.dtype!=bool
            or np.any(seeds & opposed) or np.any(seeds[1:] & ~seeds[:-1])):
        raise ValueError("Not nested seed masks")
    step = np.full(seeds.shape,-2,np.int32)
    why = np.zeros(seeds.shape,np.int8)
    veto = np.zeros_like(why)
    for genes,old,index,new in graph.blocks(a,calls):
        fixed,offers = old.tolist(),new.tolist()
        local_sp = sp[genes].tolist()
        for s in range(3):
            step[s,index],why[s,index],veto[s,index] = local(
                local_sp,lca,fixed,offers,seeds[s,index],opposed[index])
    log = inventory(step,why,veto)
    return decode(calls,step,veto),step,why,veto,log
