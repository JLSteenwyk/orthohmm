"""R312. Non-transitive, competing HMM joins, with terminal evidence ablations."""
import numpy as np

import terminal_model as model
from fragment_inputs import trial
from reference import contains
from profile_link import cross
from scope import composition


def separation(u,v,value,n,eligible):
    """Compare distinct incident partners. Repeated representatives are not rivals."""
    result = np.full(len(u),-np.inf)
    selected = np.flatnonzero(eligible&(value>0))
    if not len(selected):
        return result
    lo,hi = np.minimum(u,v),np.maximum(u,v)
    code = lo[selected].astype(np.int64)*n+hi[selected]
    pos = np.lexsort((selected,-value[selected],code))
    first = selected[pos[np.r_[True,np.diff(code[pos])!=0]]]
    x,y,s = lo[first],hi[first],value[first]
    top = np.zeros(n,float)
    np.maximum.at(top,x,s)
    np.maximum.at(top,y,s)
    strongest = (top[x]==s)&(top[y]==s)
    # Adding both orientations lets us take the runner-up for each endpoint.
    index = np.r_[x,y]
    order = np.lexsort((-np.r_[s,s],index))
    roots,begin,count = np.unique(index[order],return_index=True,return_counts=True)
    runner = np.zeros(n,float)
    multiple = count>1
    runner[roots[multiple]] = np.r_[s,s][order[begin[multiple]+1]]
    gap = 1-np.maximum(runner[x],runner[y])/s
    result[first[strongest]] = gap[strongest]
    return result


def link_control(g,sp,lengths,h,mode):
    sizes,rich,_,masks = composition(g,sp)
    links,_ = trial.rec.evidence.collect(sp,h,g,np.arange(len(g),dtype=np.int32),sizes,masks)
    x,y = links.left,links.right
    u,v = g[x],g[y]
    ratio = np.minimum(lengths[x],lengths[y])/np.maximum(lengths[x],lengths[y])
    allow = (links.gap>=.15)&(ratio>=1/3)&(ratio<=.90)
    if mode=="seq":
        allow &= links.copy_margin>=0
    scale = .75 if mode=="phy" else .50
    for label,allowed in (("matched",allow&(ratio>=scale)),("relaxed",allow),
                          ("short",allow&(ratio<scale)),("short_mutual",allow&(ratio<scale)&links.reciprocal)):
        margin = separation(u,v,links.score,len(sizes),allowed)
        use = margin>0
        yield "heads_"+label,u[use],v[use]


def coverage(z):
    q,p,a,b = (z[k] for k in ("ql","pl","full","reverse"))
    small,large = np.minimum(q,p),np.maximum(q,p)
    x = np.where(q>p,a[:,3],a[:,1])
    y = large-np.where(q>p,a[:,4],a[:,2])
    r = np.where(q>p,b[:,1],b[:,3])
    s = large-np.where(q>p,b[:,2],b[:,4])
    terminal = 10*np.minimum(x,y)<=large
    supported = (10*np.maximum(x,r)<=large)|(10*np.maximum(y,s)<=large)
    return a[:,5]/small,b[:,5]/small,terminal,supported


def policy(g,sp,lengths,z):
    u,v = z["src"],z["target"]
    short = np.minimum(z["ql"],z["pl"])
    strength = z["full"][:,0]/np.sqrt(short)
    basic = (~z["overlap"])&(z["e"]<1e-4)
    enough = z["reverse_e"]<1e-4
    cov,rev,end,both = coverage(z)
    matched = (cov>=.50)&(rev>=.50)&enough
    precise = (cov>=.70)&(rev>=.70)&enough
    space = np.bincount(sp,weights=lengths)[sp[z["q"]]]
    band_ok = model.heuristic(z["ordinary"],z["pl"],space)<1e-4
    # This control replaces the significance filter only; full path tests stay fixed.
    rules = dict(base=cov>=.50,terminal=(cov>=.50)&end,two=matched,reciprocal=matched&both,
                 strong=precise&both,global_size=matched&both&(z["all_e"]<1e-4),
                 band=matched&both&band_ok)
    for pool,eligible in (("all",np.ones(len(u),bool)),("disjoint",~z["overlap"])):
        gap = separation(u,v,strength,int(g.max())+1,eligible)
        for scope,filtered in (("general",basic),("simple",basic&z["copy_free"]),
                               ("leader",basic&(z["leader"]>0))):
            for label,test in rules.items():
                for tag,crit in (("best",gap>0),("margin",gap>=.15)):
                    take = filtered&test&crit
                    yield "_".join((pool,scope,label,tag)),u[take],v[take]


def proposals(g,sp,lengths,h,mode,z):
    from itertools import chain
    for label,u,v in chain(link_control(g,sp,lengths,h,mode),policy(g,sp,lengths,z)):
        if len(np.unique(np.r_[u,v]))!=2*len(u):
            raise ValueError("Source used twice")
        yield label,u,v


def apply(g,sp,prior,u,v):
    sizes,_,_,masks = composition(g,sp)
    if np.any(masks[u]&masks[v]) or len(np.unique(np.r_[u,v]))!=2*len(u):
        raise ValueError("Not a disjoint assignment")
    order = np.argsort(g,kind="stable")
    off = np.r_[0,np.cumsum(sizes)]
    keys = cross(u,v,order,off)
    if len(keys) and np.any(sp[keys//len(g)]==sp[keys%len(g)]):
        raise ValueError("Within-species pair")
    new = np.arange(len(sizes),dtype=g.dtype)
    new[v] = u
    return new[g],keys[~contains(prior,keys)]
