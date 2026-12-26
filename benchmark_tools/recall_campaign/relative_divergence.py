"""R170. Contrast copy divergence against speciation distances in the same run."""
import numpy as np


def centers(index, values, length):
    """Robust medians and counts per integer cell, zero center for absent cells."""
    order = np.lexsort((values,index))
    groups, start, count = np.unique(index[order],return_index=True,return_counts=True)
    result = np.zeros(length,float)
    result[groups] = (values[order[start+(count-1)//2]]+values[order[start+count//2]])*.5
    return result,np.bincount(index,minlength=length)


def residuals(keys, sp, group, identities, trusted):
    # An internal scale model, not calibrated chronological time. Collapse
    # repeated copies in each family/taxon-pair cell before taking medians.
    n = len(sp)
    x,y = np.divmod(keys,n)
    if np.any(group[x]!=group[y]) or np.any(sp[x]==sp[y]):
        raise ValueError("Need within-root, between-species observations")
    if not np.all(np.isfinite(identities)) or np.any(identities<0) or np.any(identities>1):
        raise ValueError("Bad identity")
    width = int(sp.max())+1
    count = width**2
    pair = np.minimum(sp[x],sp[y]).astype(np.int64)*width+np.maximum(sp[x],sp[y])
    family = group[x]
    ref = np.flatnonzero(trusted & (identities>0))
    code, reverse = np.unique(family[ref]*np.int64(count)+pair[ref],return_inverse=True)
    fam, species = np.divmod(code,count)
    values = np.log(-np.log(np.clip(identities.astype(float),.01,.99)))
    cell,_ = centers(reverse,values[ref],len(code))
    rates = np.zeros(int(group.max())+1)
    for _ in range(3):
        exposure, peers = centers(species,cell-rates[fam],count)
        rates, support = centers(fam,cell-exposure[species],len(rates))
    errors = values - exposure[pair] - rates[family]
    divergence, mind = centers(np.r_[x[ref],y[ref]],np.tile(errors[ref],2),n)
    # Shrink leaf-level deviations toward the family scale.
    local = divergence * mind/(mind+5.)
    valid = (peers[pair]>=10)&(support[family]>=3)
    return dict(log_excess=errors.astype(np.float32),
                local=(errors-local[x]-local[y]).astype(np.float32),
                complete=valid,leaf_anchors=np.minimum(mind[x],mind[y]).astype(np.int32),
                cells=support[family].astype(np.int32),other_families=peers[pair].astype(np.int32))


def rules(features, q, tree, vote, other):
    hit,margin,peer,cross,direct,recent,both = q.T
    clear = (margin>0)&(cross<=0)
    no_competitor = other==0
    scarce = tree["copies"]*5<=tree["taxa"]
    weak = tree["codes"]==3
    one = tree["copies"]==1
    confident = (margin>.025)&(cross<=0.)
    trusted = (vote>0)&no_competitor
    supported = features["complete"]
    yield "previous_one_margin",one&confident
    for source in ("log_excess","local"):
        for rate in (1.,1.25,1.5,2.):
            normal = supported & (features[source] <= np.log(rate)) & (hit>0)
            for name,mask in (
                    ("one",one&confident),("clear",clear),("age",one),
                    ("sparse",scarce&clear),("supported",confident&trusted),
                    ("unique",confident&(peer>0)),("quartet",clear&(direct>0)),
                    ("root",clear&weak),("no_rival",confident&no_competitor),
                    ("near",one&clear&no_competitor),("both",clear&(vote==2)),
                    ("weak",confident&weak),("sisters",scarce&trusted),
                    ("isolated",confident&(tree["shadow"]==0)),
                    ("strong",confident&(features["leaf_anchors"]>=3)&one)):
                yield f"{source}_{rate}_{name}",normal&mask
