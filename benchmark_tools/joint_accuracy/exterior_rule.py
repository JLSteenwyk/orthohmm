"""J056. Veto a Seq split when repeated taxa cannot cover an exterior lineage."""
from itertools import combinations, product

import numpy as np

from scope_gate import evidence
from structural_stability import together


def policies(diagnostics=False):
    out = {}
    for cut, guard, residual in product((None,.95,.8,.5),(False,True),("mixed","all","union")):
        base = f'{"any" if cut is None else round(100*cut)}_{"veto" if guard else "plain"}_{residual}'
        for ablate in ((False,True) if diagnostics else (False,)):
            label = ("ignore_" if ablate else "")+base
            out[label] = dict(mode="seq", policy=label, cut=cut, guard=guard, residual=residual,
                              ablate=ablate)
    return out


def covered(sp, before, after, background):
    """Return R, observed background, and whether any potentially exterior taxon occurs."""
    support = False
    observed, outside = True, False
    for k in np.unique(before):
        indices = np.flatnonzero(before == k)
        g = after[indices]
        children = np.unique(g)
        if len(children)<2:
            continue
        support = True
        _, first, bins = np.unique(sp[indices],return_index=True,return_inverse=True)
        ref = indices[first]
        bg = background[np.ix_(ref,ref)]
        if not np.array_equal(bg[np.ix_(bins,bins)],background[np.ix_(indices,indices)]):
            raise ValueError("Inconsistent species background")
        observed &= bool((bg>=0).all())
        lineages = [np.unique(bins[g==i]) for i in children]
        for a,b in combinations(lineages,2):
            shared = np.intersect1d(a,b)
            if len(shared) < 2:
                return False,False,False
            radius = bg[np.ix_(shared,shared)].max()
            remaining = np.setxor1d(a,b)
            outside |= bool((bg[np.ix_(remaining,shared)] > radius).all(axis=1).any())
    return support,observed,outside


# Columns are predicates for a whole alternative, not scores for individual edges.
JOIN, SPLIT, READY, OUTSIDE, BOTH, ADD, AGREE, UNOPPOSED, LOOSE, BELOW80 = range(10)


def evidence_rows(d, blocks, proposal, ev, p, q, z):
    if d.mode!="seq":
        raise ValueError("Seq only")
    result = np.zeros((len(ev.blocks),10),bool)
    bg = z[:,evidence.dense.FIELDS["seq"].index("filled_background")]
    for i,j in enumerate(ev.blocks):
        b = blocks[j]
        m,idx = b.members,b.index
        sp = d.sp[m]
        old, new = d.group[m],proposal.group[m]
        before,after = together(old),together(new)
        plus,minus = (~before & after),(before & ~after)
        original,calls = d.called[idx], proposal.events[idx]>=0
        if (not np.array_equal(original,before[b.x,b.y])
                or not np.array_equal(calls,after[b.x,b.y])):
            raise ValueError("Not Seq group membership")
        changed = idx[original!=calls]
        was = d.called[changed]
        added,removed = bool((~was).any()),bool(was.any())
        join = added and not removed and not minus.any() and not (plus & together(sp)).any()
        split = observed = exterior = False
        if removed and not added and not plus.any():
            a = np.zeros((len(m),len(m)),float)
            a[b.x,b.y] = a[b.y,b.x] = bg[idx]
            split,observed,exterior = covered(sp,old,new,a)
        support = np.where(was, np.minimum(p[changed],q[changed])<=.5, np.maximum(p[changed],q[changed])>=.5)
        result[i] = (join,split,observed,exterior,added and removed,added,ev.consensus[i,0],
                     ev.unopposed[i],ev.unopposed[i] and support.all(),
                     np.maximum(p[changed],q[changed]).max()<.80)
    return result


def decision(info, rule, *, diagnostics=False):
    if (rule != policies(diagnostics).get(rule.get("policy")) or info.ndim!=2
            or info.shape[1]!=10 or info.dtype!=bool or (info[:,JOIN] & info[:,SPLIT]).any()):
        raise ValueError("Unsupported decision")
    keep = info[:,JOIN].copy()
    if rule["guard"]:
        keep &= info[:,UNOPPOSED]
    split = info[:,SPLIT] & info[:,READY]
    if not rule["ablate"]:
        split &= ~info[:,OUTSIDE]
    if rule["cut"] is not None:
        split &= info[:,{.95:UNOPPOSED,.80:BELOW80,.5:AGREE}[rule["cut"]]]
    remainder = info[:,ADD] & ~info[:,JOIN]
    if rule["residual"]=="mixed":
        remainder &= info[:,BOTH]
    support = info[:,AGREE]
    if rule["residual"]=="union":
        support = np.where(info[:,BOTH],info[:,LOOSE],support)
    return keep | split | (remainder & support)
