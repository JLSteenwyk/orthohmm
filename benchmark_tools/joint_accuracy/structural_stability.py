"""J050. Sensitivity of a revision to taxon deletion, with initial scores fixed."""
import numpy as np

import ancestry_opt as opt


def together(group):
    return group[:,None]==group[None,:]


def structure(sp,g,h):
    if not len(g) or sp.shape!=g.shape or h.shape!=g.shape:
        raise ValueError("Invalid membership test")
    before,after = together(g),together(h)
    split,join = before&~after,after&~before
    if split.any() and join.any():
        return "rearrangement","mixed"
    if not (split.any() or join.any()):
        return "pairs","unaltered"
    crossing = (split|join)&together(sp)
    overlap = len(np.unique(sp[crossing.any(axis=1)]))
    return ("split" if split.any() else "join"),("separate","one","multiple")[min(2,overlap)]


def solve(mode,guide,sp,w,g,old):
    """A reduced trial uses the original calls unless there is a unique positive gain."""
    if mode=="phy":
        part,events,unique,_ = opt.phylogeny(w,sp,*guide)
        calls = events>=0
    elif mode=="seq":
        part,unique = opt.sequence(w,sp)
        calls = together(part)&~together(sp)
    else:
        raise ValueError("Unexpected mode")
    if not unique or w[calls].sum()<=w[old].sum():
        return g,old,False
    return part,calls,True


def count(d,block,before,after,original,call,weights):
    """Only omit a taxon if at least one changed link can still be evaluated."""
    sp = d.sp[block.members]
    revised = (original!=call)&np.triu(np.ones_like(call),k=1)
    i,j = np.nonzero(revised)
    exposed = np.zeros(len(i),np.int32)
    matched = np.zeros(len(i),np.int32)
    tested = full = exact = gains = 0
    for taxon in np.unique(sp):
        remain = sp!=taxon
        valid = remain[i]&remain[j]
        if not valid.any():
            continue
        take = np.ix_(remain,remain)
        group,new,success = solve(d.mode,d.guide,sp[remain],weights[take],before[remain],original[take])
        order = remain.cumsum()-1
        x,y = order[i[valid]],order[j[valid]]
        same = new[x,y]==call[take][x,y]
        exposed[valid]+=1
        matched[valid]+=same
        gains+=int(success)
        tested+=1
        full+=int(same.all())
        exact+=int(np.array_equal(new,call[take]) and np.array_equal(together(group),together(after[remain])))
    opportunities = len(np.unique(sp))-2
    if (not len(i) or np.any(exposed!=opportunities) or (matched>exposed).any()
            or not 0<=exact<=full<=gains<=tested):
        raise ValueError("Incomplete sensitivity accounting")
    return dict(omissions=tested,improved=gains,full=full,exact=exact,
                exposed=int(exposed.sum()),matched=int(matched.sum()),
                least_agreement=float(matched.min()/opportunities) if opportunities else None,
                omit="none" if not tested else "stable" if full==tested else "variable")


def evaluate(d,block,alt,vectors):
    m,idx,x,y = block.members,block.index,block.x,block.y
    sp = d.sp[m]
    before,after = d.group[m],alt.group[m]
    category,overlap = structure(sp,before,after)
    n = len(m)
    def matrix(z):
        a = np.zeros((n,n),dtype=z.dtype)
        a[x,y] = a[y,x] = z[idx]
        return a
    old = matrix(d.called)
    call = matrix(alt.events>=0)
    if np.any(alt.events[idx]==-2) or np.array_equal(old,call):
        raise ValueError("Only score whole revisions")
    added,dropped = call&~old,old&~call
    kind = "both" if added.any() and dropped.any() else "add" if added.any() else "drop"
    data = dict(structure=category,overlap=overlap,direction=kind)
    for name in ("proposal","profile","second"):
        w = matrix(vectors[name])
        group,new,gain = solve(d.mode,d.guide,sp,w,before,old)
        exact = np.array_equal(new,call) and np.array_equal(together(group),together(after))
        if name=="proposal":
            if not (exact and gain):
                raise ValueError("Full proposal not reproducible")
            data.update(count(d,block,before,after,old,call,w))
        else:
            data[name+"_preserved"] = int(((new==call)&(old!=call)).sum())//2
            data[name+"_exact"] = int(exact)
    data["concur"] = ("both" if data["profile_exact"] else "second") if data["second_exact"] else (
                       "profile" if data["profile_exact"] else "neither")
    return data
