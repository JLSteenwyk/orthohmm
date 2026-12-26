"""R169. Explore nested copy groups using outgroup agreement; no reference inputs."""
import numpy as np
from numba import njit
from core_repair import top_hits
from graft import locations


@njit(cache=True)
def characterize(child, host, genes, offsets, sp, g, root, lca, lengths, loc, high, rival, best):
    values = np.zeros((len(child), 25),np.float64)
    for pair in range(len(child)):
        c,p = child[pair],host[pair]
        left = genes[offsets[c]:offsets[c+1]]
        right = genes[offsets[p]:offsets[p+1]]
        node = root[c]
        inner, outer = 0,0
        agree, reject = 0,0
        hits, other, support, disagree = 0,0,0,0
        rev, foreign, dual, matched = 0,0,0,0
        same, mutual, rich, coverage = 0,0,0,0
        shared, strong, minfrac, avg = 0,0,1.,0.
        score, weak, conserved = 0.,0.,0
        for y in right:
            if lca[node,sp[y]]==node:
                inner+=1
            else:
                outer+=1
        for x in left:
            i,a = loc[x],sp[x]
            twin = -1
            ok = False
            outside_best = 0.
            for y in right:
                t = sp[y]
                if t==a:
                    twin = y
                    continue
                if lca[node,t]==node:
                    continue
                forward = best[i,t]
                backward = best[loc[y],a]
                outside_best = max(outside_best,high[i,t])
                if forward==y:
                    hits+=1
                    score+=high[i,t]
                    ok=True
                    if rival[i,t] <= .85*high[i,t]:
                        strong+=1
                elif forward>=0:
                    other+=1
                    if rival[i,t] <= .85*high[i,t]:
                        disagree+=1
                if backward==x:
                    rev+=1
                    if forward==y:
                        dual+=1
                elif backward>=0 and g[backward]!=p:
                    foreign+=1
                if backward==x or forward==y:
                    matched+=1
            if ok:
                coverage+=1
            if twin<0:
                continue
            j = loc[twin]
            shared+=1
            minfrac = min(minfrac,min(lengths[x],lengths[twin])/max(1.,lengths[x],lengths[twin]))
            equal = best[i,a]==twin
            identical = best[j,a]==x
            same+=int(equal or identical)
            mutual+=int(equal and identical)
            if equal and high[i,a] >= outside_best and high[i,a]>0.:
                rich+=1
            if equal and identical:
                margin = min(1.-rival[i,a]/high[i,a],1.-rival[j,a]/high[j,a])
                avg += margin
                if margin>=.15:
                    conserved+=1
            for tax in range(best.shape[1]):
                if lca[node,tax]==node:
                    continue
                a1,b1 = best[i,tax],best[j,tax]
                if a1<0 or b1<0:
                    continue
                if a1==b1:
                    agree+=1
                    if g[a1]==p:
                        support+=1
                elif rival[i,tax] <= .85*high[i,tax] and rival[j,tax] <= .85*high[j,tax]:
                    reject+=1
                else:
                    weak+=1
        row = values[pair]
        row[0],row[1],row[2],row[3] = len(left),inner,outer,shared
        row[4],row[5],row[6],row[7],row[8] = hits, other, support, disagree, rev
        row[9],row[10],row[11],row[12] = foreign, dual, matched,coverage
        row[13],row[14],row[15],row[16] = same,mutual,rich,conserved
        row[17],row[18],row[19],row[20],row[21] = agree,reject,weak,strong,minfrac
        row[22],row[23],row[24] = avg,score,node
    return values


FIELDS = ("copies","inner","outer","shared","hits","other","support","disagree","rev",
          "foreign","dual","matched","coverage","same","mutual","recent","conserved",
          "agree","reject","weak","strong","ratio","margins","score","node")


def features(sp, pre, can, g, lca, lengths, hits):
    free = (np.bincount(can)[can]==1)&(np.bincount(pre)[pre]>1)
    size = np.bincount(g)
    species_count = int(sp.max())+1
    if not np.all(np.bincount(g[free],minlength=len(size))[g[free]]==size[g[free]]):
        raise ValueError("Recovery crosses isolated-copy boundary")
    if len(np.unique(g[free].astype(np.int64)*species_count+sp[free])) != free.sum():
        raise ValueError("Repeated species in recovered island")
    root = locations(g,sp,len(size),lca)
    genes = np.flatnonzero(free)
    genes = genes[np.argsort(g[genes],kind="stable")]
    offsets = np.r_[0,np.cumsum(np.bincount(g[genes],minlength=len(size)))]
    loc = np.full(len(g),-1,np.int32)
    loc[genes]=np.arange(len(genes))
    high, rival, best = top_hits(*hits,sp,loc,genes,species_count)
    # Direction determined by nested taxon ranges, not by gene identifiers.
    i,t = np.nonzero(best>=0)
    x,y = genes[i],best[i,t]
    use = free[y] & (pre[x]==pre[y]) & (g[x]!=g[y])
    a,b = g[x[use]],g[y[use]]
    node = lca[root[a],root[b]]
    use = (root[a]!=root[b]) & ((node==root[a])|(node==root[b]))
    low = root[a]==node
    child = np.where(low,b,a)[use]
    parent = np.where(low,a,b)[use]
    links = np.unique(child.astype(np.int64)*len(size)+parent)
    c,p = np.divmod(links,len(size))
    data = characterize(c,p,genes,offsets,sp,g,root,lca,lengths,loc,high,rival,best)
    keep = (data[:,2]>0)&(data[:,3]>0)
    return dict(child=c[keep],parent=p[keep],values=data[keep],fields=np.asarray(FIELDS),
                offsets=offsets,genes=genes,root=root)


def policies(f):
    v = dict(zip(FIELDS,f["values"].T))
    n,o = v["copies"],v["outer"]
    pairs = n*o
    overlap = v["shared"]==n
    broad = v["hits"]>=1
    majority = v["hits"]*2>=pairs
    yes = v["hits"]==pairs
    robust = (v["reject"]==0)&(v["foreign"]==0)
    some = (v["support"]>=1)&(v["disagree"]==0)
    conserved = v["ratio"]>=.75
    same = v["same"]>0
    young = (v["recent"]==v["shared"]) & same
    unique = (v["mutual"]==v["shared"]) & (v["conserved"]>=1)
    seen = (v["coverage"]==n)
    strong = v["strong"]*2>=pairs
    for label,condition in (
        ("all", n>0), ("outgroup", broad), ("both", broad&same),
        ("coincident", some), ("majority", majority&same),
        ("reciprocal", majority&unique), ("unanimous", yes),
        ("recent",young&broad), ("recent_covered",young&seen),
        ("recent_contained", young&overlap&majority),
        ("recent_strong", young&overlap&strong&conserved),
        ("covered", seen&robust&majority), ("veto", majority&robust&unique),
        ("symmetric", yes&robust&same), ("coherent", some&majority&robust&same),
        ("specific", some&robust&young&overlap&conserved),
        ("copies_only", (n>=2)&robust&broad&same),
        ("shared_context", (v["agree"]>=2)&majority&robust&young),
        ("whole", yes&unique&overlap&young&robust),
        ("high", (v["strong"]==pairs)&overlap&robust&young),
        ("multitaxon", (o>1)&yes&robust&same),
        ("concordant", (v["matched"]==pairs)&robust&conserved&some),
        ("dual", (v["dual"]>=1)&some&overlap&robust)):
        yield label,condition


def choose(f,use,stars=False):
    v = dict(zip(FIELDS,f["values"].T))
    support = (v["hits"]+v["support"]+v["strong"]+v["mutual"]+v["recent"]+v["margins"])
    strength = (support+1.) * np.log1p(v["score"]+v["outer"])/(1+v["reject"]+v["foreign"]+v["other"])
    x,y = f["child"],f["parent"]
    order = np.flatnonzero(use)
    order = order[np.lexsort((y[order],x[order],-strength[order]))]
    outgoing, incoming = set(),set()
    for i in order:
        if x[i] in outgoing or x[i] in incoming or y[i] in outgoing or (not stars and y[i] in incoming):
            continue
        yield i
        outgoing.add(x[i])
        incoming.add(y[i])


def insert(f,g,sp,lca,which):
    genes,offsets,roots = f["genes"],f["offsets"],f["root"]
    new, keys = g.copy(),[]
    for i in which:
        c,p = f["child"][i],f["parent"][i]
        x,y = genes[offsets[c]:offsets[c+1]],genes[offsets[p]:offsets[p+1]]
        exterior = y[lca[roots[c],sp[y]]!=roots[c]]
        if not len(exterior) or np.any(new[x]!=c) or np.any(new[y]!=p):
            raise ValueError("Overlapping parent and child roles")
        new[x]=p
        for a in x:
            keys.extend(min(int(a),int(b))*len(g)+max(int(a),int(b)) for b in exterior)
    return new,np.sort(np.asarray(keys,dtype=np.int64))
