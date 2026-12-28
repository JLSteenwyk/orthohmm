"""R974: sensitivity to substituting a false call for an added true call."""
from types import SimpleNamespace

import numpy as np

from common import HERE
from endpoint_tables import values
from panel import ENDPOINTS
from report import table
from scores import flatten
from validation_register import C, check, movement, records, verify_counts


SIZES = {"OrthoBench":70, "SwissTrees":18, "Three Kingdoms":255}
AXES = ("precision","recall")


def counts(ep, lines):
    # Rows hold a fixed reference total and the same six movements
    # that produce the control and recovered prediction sets.
    before, after, capacity, widths = [], [], [], []
    for i,r in enumerate(lines):
        n = float(r["positives"])
        if int(r["index"])!=i or not n.is_integer() or n<1:
            raise ValueError("Invalid positive count or unit")
        if ep=="OrthoBench":
            width = round(1/float(r["weight"]))
            if width*(width+1)!=2*n:
                raise ValueError("Inconsistent reference size")
        else:
            width = 1
        check(r["weight"],1/width,"unit weight")
        widths.append(width)
        m = movement(r)
        capacity.append(m["added_tp"])
        for dest,a,b in ((before,"lost_tp","removed_fp"),(after,"added_tp","added_fp")):
            tp = m["retained_tp"] + m[a]
            fp = m["retained_fp"] + m[b]
            if tp>n:
                raise ValueError("Too many positives")
            dest.append([tp,fp,int(n)-tp])
    ref = SimpleNamespace(name=ep,macro=ep in ("SwissTrees","TreeFam-A"),
                          groups=[range(d+1) for d in widths])
    return ref,np.array(before),np.array(after),np.array(capacity)


def source(mode, ep):
    label = "OrthoHMM2-"+mode.title()
    delta, = records("R493_deltas",mode=mode,endpoint=ep)
    old, = records("R668_scores",configuration=label,endpoint=ep,arm="control")
    new, = records("R668_scores",configuration=label,endpoint=ep,arm="recovery")
    verify_counts(movement(delta), old, new)
    units = records("R720a_moves",mode=mode,endpoint=ep)
    if ep not in SIZES:
        if units:
            raise ValueError("Unexpected unit level")
        units = [dict(delta,positives=delta["positive_n"],weight=1,index=0)]
    if len(units)!=SIZES.get(ep,1):
        raise ValueError("Missing units")
    totals = [movement(r) for r in units]
    if {k:sum(m[k] for m in totals) for k in C}!=movement(delta):
        raise ValueError("Movements have changed")
    ref,a,b,cap = counts(ep,units)
    for src,truth in ((a,old),(b,new)):
        if list(src.sum(axis=0))!=[int(truth[k]) for k in ("tp","fp","fn")]:
            raise ValueError("Scored counts have changed")
        for x,y in zip(flatten(ref,src),values(truth),strict=True):
            check(x,y,"score")
    return ref,a,b,cap


def margin(ref, before, after, cap, axis, most):
    control = flatten(ref,before)[axis]
    observed = flatten(ref,after)[axis]
    if observed<control or cap.sum()<=0 or (cap>after[:,0]).any() or (cap<0).any():
        raise ValueError("Requires an observed nonloss and valid additions")
    # Within the same endpoint each replacement costs the same
    # per unit, because both prediction and positive totals are fixed.
    if ref.macro:
        denominators = after[:,0]+after[:,axis+1]+4
    else:
        denominators = [len(g)-1 for g in ref.groups]
    order = np.argsort(np.array(denominators)*(1 if most else -1),kind="stable")
    capacity = cap[order]
    starts = np.cumsum(capacity)-capacity

    def rates(k):
        part = np.clip(k-starts,0,capacity)
        trial = after.copy()
        trial[order] += part[:,None]*np.array([-1,1,1])
        return flatten(ref,trial)

    total = int(cap.sum())
    # total+1 denotes exhaustion with no strict crossing. Equality
    # must never terminate the search on a rounded tree endpoint.
    lo,hi = 0,total+1
    while hi-lo>1:
        k = (lo+hi)//2
        if rates(k)[axis]<control:
            hi = k
        else:
            lo = k
    last = rates(lo)
    end = rates(hi) if hi<=total else None
    if last[axis]<control or (end and end[axis]>=control):
        raise ValueError("Inconsistent crossing")
    return dict(axis=AXES[axis],order="most" if most else "least",
                control=control,recovery=observed,added_tp=total,one=rates(1)[axis],
                last_safe_n=lo,last_rate=last[axis],last_f1=last[2],
                first_loss_n=hi if end else "NA",first_rate=end[axis] if end else "NA",
                first_f1=end[2] if end else "NA")


def results():
    for mode in ("seq","phy"):
        for ep in ENDPOINTS:
            inputs = source(mode,ep)
            for axis in range(2):
                for most in (True,False):
                    yield dict(mode=mode,endpoint=ep,**margin(*inputs,axis,most))


def run():
    table(HERE/"R974_margins.tsv",list(results()))


if __name__=="__main__":
    run()
