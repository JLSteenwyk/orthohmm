"""J008. Triplet residuals and recorded evidence for, not truth about, events."""
import numpy as np
from numba import njit

import witness_features as witness


TRIPLET = ("triplet_fraction","residual","max_residual","excess_separation",
           "max_excess","ordering","confidence_agreement","confidence_reversal",
           "observed_near","expected_near","confidence_wrong_near","confidence_missed_near",
           "prior_group")
TREE = ("guide_distance","relative_guide_distance","same_source","original_pair",
        "gene_tree","speciation","duplication","uncertain","multiple_overlap","overlap_fraction",
        "mapping_conflict","support","tree_distance","asymmetry","tree_relative")
CONTRAST = witness.FIELDS+TRIPLET
FIELDS = {"seq":CONTRAST,"phy":CONTRAST+TREE}
SETS = {k:dict(witness=len(witness.FIELDS),contrast=len(CONTRAST)) for k in FIELDS}
SETS["phy"]["tree"] = len(FIELDS["phy"])


@njit(cache=True)
def contrast(a,b):
    # Preserve sign-reversal exactly even when the residual will be tiny.
    return (a-b)/(.02+(a+b))


@njit(cache=True)
def _triplet(h,bg,g,f,x,y,out):
    a,b = h.species[x],h.species[y]
    ab = witness.distance(h,bg,a,b,g,f)
    xy = witness._deficit(h,x,y)
    observed = matched = near_obs = near_exp = 0
    residual = peak = excess = top = 0.
    support = reversal = spurious = missing = 0.
    n = h.best.shape[1]
    for t in range(n):
        if t==a or t==b:
            continue
        u = h.best[x,t]
        if u<0 or u!=h.best[y,t]:
            continue
        at = witness.distance(h,bg,a,t,g,f)
        bt = witness.distance(h,bg,b,t,g,f)
        xu = witness._deficit(h,x,u)
        yu = witness._deficit(h,y,u)
        if min(at,bt,xu,yu)<0:
            continue
        observed+=1
        # A common local multiplicative rate should approximately cancel.
        d = contrast(xu,yu)
        expected = contrast(at,bt)
        diff = abs(d-expected)
        residual+=diff
        peak=max(peak,diff)
        dev = abs(d)-abs(expected)
        excess+=dev
        top=max(top,dev)
        strength = min(abs(d),abs(expected))
        if d*expected>0.:
            matched+=1
            support+=strength
        else:
            reversal+=strength
        if min(ab,xy)<0.:
            continue
        short = (min(xu,yu)-xy)/(.02+min(xu,yu)+xy)
        expected_short = (min(at,bt)-ab)/(.02+min(at,bt)+ab)
        near_obs+=int(short>0.)
        near_exp+=int(expected_short>0.)
        spurious+=max(0.,min(short,-expected_short))
        missing+=max(0.,min(-short,expected_short))
    out[0] = observed/max(1,n-2)
    if observed:
        out[1],out[2] = residual/observed,peak
        out[3],out[4] = excess/observed,top
        out[5],out[6],out[7] = matched/observed,support/observed,reversal/observed
        if min(ab,xy)>=0.:
            out[8],out[9] = near_obs/observed,near_exp/observed
            out[10],out[11] = spurious/observed,missing/observed
    out[12] = int(g==f)


@njit(cache=True)
def triplets(h,bg,groups,x,y):
    if len(x)!=len(y):
        raise ValueError("Unpaired interactions")
    output = np.full((len(x),len(TRIPLET)),-1.,np.float32)
    for i in range(len(x)):
        a,b = x[i],y[i]
        _triplet(h,bg,groups[a],groups[b],a,b,output[i])
    return output


def tree_columns(obs,x,y,called,guide,events):
    z = np.full((len(x),len(TREE)),-1.,np.float32)
    sp = obs.graph.species
    dist = guide.distances[sp[x],sp[y]]
    pos = guide.distances[guide.distances>0]
    z[:,0] = dist
    if pos.size:
        z[:,1] = dist/np.median(pos)
    z[:,2] = obs.source[x]==obs.source[y]
    z[:,3] = called
    z[:,4] = 0.
    for k,(a,b) in enumerate(zip(x,y)):
        e = events.get((min(a,b),max(a,b)))
        if e is None:
            continue
        if obs.source[a]!=obs.source[b]:
            raise ValueError("Unexpected gene tree")
        z[k,4:] = (1.,e.pair_event=="speciation",e.pair_event=="duplication",
                   e.pair_event=="uncertain",e.overlap>=2,e.fraction,e.conflict,
                   e.support,e.distance,e.span/(.02+e.distance),e.distance/(.02+dist[k]))
    return z


def gather(mode,obs,bg,x,y,called,guide=None,events=None):
    if (mode=="seq")!=(guide is None and events is None):
        raise ValueError("Invalid evidence for mode")
    h,g = obs.graph,obs.group
    parts = [witness.features(h,bg,g,x,y),triplets(h,bg,g,x,y)]
    if mode=="phy":
        parts.append(tree_columns(obs,x,y,called,guide,events))
    z = np.column_stack(parts)
    if not np.isfinite(z).all() or z.shape!=(len(x),len(FIELDS[mode])):
        raise ValueError("Invalid evidence")
    return z
