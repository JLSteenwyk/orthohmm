"""J055. Geometry of an observed split; no synthetic lineages enter the evidence."""
from itertools import combinations

import numpy as np

from lineage_rules import distance_cutoffs, evidence


def signals(sp, daughter, peak, bg):
    """Return evidence for each sibling pair. Missing observations stay explicit."""
    mid, upper = distance_cutoffs(sp,bg)
    taxa, first, idx = np.unique(sp, return_index=True, return_inverse=True)
    distance = bg[np.ix_(first,first)]
    inside = ~np.eye(len(taxa),dtype=bool)
    all_pairs = distance[inside & (distance >= 0)]
    farthest = max(all_pairs,default=-1.)
    labels = np.unique(daughter)
    children = {}
    for layer in labels:
        active = daughter == layer
        children[layer] = np.unique(idx[active])
    for l,r in combinations(labels,2):
        a,b = children[l],children[r]
        shared = np.intersect1d(a,b)
        if len(shared)<2:
            raise ValueError("A registered R split needs repeated copies")
        shared_bg = distance[np.ix_(shared,shared)][np.triu_indices(len(shared),1)]
        observed = shared_bg[shared_bg>=0]
        spread = max(observed,default=-1.)
        union = np.union1d(a,b)
        singles = np.setdiff1d(union,shared)
        gap = distance[np.ix_(singles,shared)]
        exterior = (gap>spread).all(axis=1) if spread>=0 else np.zeros(len(singles),bool)
        span = spread/farthest if spread>=0 and farthest>0 else None
        row = dict(repeated=len(shared),frac_shared=len(shared)/len(union),
                   both_unique=int(len(a)>len(shared) and len(b)>len(shared)),
                   singleton_taxa=len(singles),outside=int(exterior.sum()),span=span,
                   fraction_range=(float(np.mean(all_pairs<=spread)) if spread>=0 else None),
                   distant=int(spread>=upper),background=int(len(observed)==len(shared_bg)))
        def table(i,j):
            x,y = daughter==i, daughter==j
            block = np.full(distance.shape,-1.,float)
            np.maximum.at(block,np.ix_(idx[x],idx[y]),peak[np.ix_(x,y)])
            return block
        aa,bb,ab = table(l,l),table(r,r),table(l,r)
        repeats = np.isin(np.arange(len(taxa)),shared)
        zone = repeats[:,None] & repeats[None,:] & inside
        far = zone & (distance >= upper)
        def summarize(sims,mask,normal):
            data = sims[mask]
            if not len(data) or np.min(data)<=0 or np.min(distance[mask])<0:
                return None
            if normal:
                return (-np.log(data)+.03)/(distance[mask]+.03)
            return data
        # Compare the best hit for each taxon pair, then the least supported pair
        # in either daughter. The crossed maximum covers all shared pairs.
        for subset,tag in ((zone,"shared"),(far,"far")):
            for norm in (False,True):
                key = tag+("_excess" if norm else "_margin")
                cross = summarize(ab,zone,norm)
                within = [summarize(s,subset,norm) for s in (aa,bb)]
                if cross is None or any(x is None for x in within):
                    row[key] = None
                elif norm:
                    row[key] = cross.min()-max(w.max() for w in within)
                else:
                    row[key] = min(w.min() for w in within)-cross.max()
        # Does an unpaired species outside the duplicated region see two
        # similarly plausible copies? Report the closest tie, never assign a cause.
        ties = []
        for s in singles[exterior]:
            first_,other = (aa,ab) if s in a else (bb,ab.T)
            for t in shared:
                u,v = first_[s,t],other[s,t]
                if u>0 and v>0:
                    ties.append(abs(np.log(u/v)))
        row["bridge"] = min(ties,default=None)
        yield row


def characterize(d, block, group):
    m = block.members
    sp,g,h = d.sp[m],d.group[m],group[m]
    def matrix(name):
        values = d.z[block.index,evidence.dense.FIELDS[d.mode].index(name)]
        feature = np.zeros((len(m),len(m)), dtype=float)
        feature[block.x,block.y] = feature[block.y,block.x] = values
        return feature
    sim,bg = map(matrix, ("self_relative","filled_background"))
    rows = []
    for parent in np.unique(g):
        use = g==parent
        if len(np.unique(h[use]))<2:
            continue
        corr = np.ix_(use,use)
        rows.extend(signals(sp[use],h[use],sim[corr],bg[corr]))
    if not rows:
        raise ValueError("Missing split")
    lowest = {"repeated","frac_shared","span","fraction_range","distant","background"}
    result = {}
    for k in rows[0]:
        values = [r[k] for r in rows]
        if k=="bridge":
            result[k] = min((x for x in values if x is not None),default=None)
        elif any(v is None for v in values):
            result[k] = None
        else:
            result[k] = min(values) if (k in lowest or k.endswith(("margin","excess"))) else max(values)
    return dict(comparisons=len(rows),**result)
