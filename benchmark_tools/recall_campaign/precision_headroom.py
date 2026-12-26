"""R547. Descriptive precision headroom under add-only changes; no trial selection."""
from statistics import mean

from common import HERE
from endpoint_tables import keyed, values
from panel import ENDPOINTS, prf, rows
from report import table

TARGETS = dict(zip(ENDPOINTS, (.76,.95,.85,.75,.95), strict=True))
STRETCH = dict(zip(ENDPOINTS, (.80,.99,.90,.82,.99), strict=True))
POOLED = ("VGNC", "TreeFam-A", "Three Kingdoms")


def iso_precision(p, f):
    """Minimum recall for f at precision p, or None if mathematically impossible."""
    if not (0 < p <= 1 and 0 < f <= 1):
        raise ValueError("Outside unit interval")
    if prf(p, 1)[2] < f:
        return None
    return min(1., p*f/(2*p-f))


def first(n, passes):
    if n < 0:
        raise ValueError("Negative capacity")
    if not passes(n):
        return None
    lo, hi = 0, n
    while lo < hi:
        mid = (lo+hi)//2
        if passes(mid):
            hi = mid
        else:
            lo = mid+1
    return lo


def pooled_value(row, extra_tp, extra_fp):
    """Only when one pooled contingency table reproduces the actual scorer."""
    ep = row["endpoint"]
    if ep not in POOLED:
        raise ValueError("Not a pooled endpoint")
    tp, fp, fn = (int(row[k]) for k in ("tp","fp","fn"))
    tp, fp, fn = tp+extra_tp, fp+extra_fp, fn-extra_tp
    if min(extra_tp, extra_fp, fn, tp, fp) < 0:
        raise ValueError("Invalid change")
    if ep == "TreeFam-A":
        if int(row["reference_labels"]) != 1:
            raise ValueError("Need one pooled family for TreeFam-A")
        return prf(round((tp+2)/(tp+fp+4),8), round((tp+2)/(tp+fn+4),8))
    p, r = tp/(tp+fp), tp/(tp+fn)
    return (p,r,2*tp/(2*tp+fp+fn)) if ep == "Three Kingdoms" else prf(p,r)


def budget(row, n):
    """n extra TP, no prior losses, theoretical maximum new FP preserving precision."""
    p = float(row["precision"])
    if p <= 0 or n > int(row["eligible_positives"])-int(row["tp"]):
        raise ValueError("Ineligible count")
    def lower(fp):
        return pooled_value(row,n,fp)[0] < p
    # Precision is monotone; doubling avoids any dependence on rounded tables.
    end = 1
    while not lower(end):
        end *= 2
    return first(end,lower)-1


def headroom(row, candidate, goal):
    old = values(row)
    if pooled_value(row,0,0) != old or budget(row,0):
        raise ValueError("Pooled scorer not reproduced")
    n = int(row["eligible_positives"])-int(row["tp"])
    needed = first(n, lambda k:pooled_value(row,k,0)[2] >= goal)
    protect = first(n, lambda k:pooled_value(row,k,1)[0] >= old[0])
    if not 0 <= candidate <= n:
        raise ValueError("Opportunity exceeds eligible misses")
    return dict(eligible_missing=n, needed_for_first_fp=protect,
                required_tp_at_zero_new_fp=needed, fp_room_all_tp=budget(row,n),
                context_ceiling_tp=candidate, fp_room_context=budget(row,candidate))


def required(row, goals):
    p,r,f = values(row)
    for tag,target in goals.items():
        recall = iso_precision(p,target)
        yield dict(mode=row["mode"],endpoint=row["endpoint"],target=tag,required_f1=target,
              precision=p,recall=r,f1=f,delta_to_goal=target-f,met=f>=target,
              recall_at_current_p=recall, min_recall_at_p_one=iso_precision(1,target),
              recall_gap_if_same_p=max(0.,recall-r) if recall is not None else None)

def run():
    data = keyed(rows(HERE/"R492_audit.tsv"), "arm", "mode", "endpoint")
    comp = keyed(rows(HERE/"R493_methods.tsv"), "panel", "configuration")
    contexts = keyed(rows(HERE/"R543_bounds.tsv"), "stratum", "raw_support", "endpoint")
    targets, placement, space = [], [], []
    for mode in ("seq","phy"):
        name = "OrthoHMM2-"+mode.title()
        focal = comp["recovery",name]
        other = comp["recovery","OrthoFinder-Phy"]
        for ep in ENDPOINTS:
            row = data["recovery",mode,ep]
            old = data["control",mode,ep]
            if values(row)[2] != float(focal[ep+"_F1"]):
                raise ValueError("Misaligned endpoints")
            goals = dict(minimum=TARGETS[ep], stretch=STRETCH[ep], match_OF=float(other[ep+"_F1"]))
            targets.extend(required(row, goals))
            if ep in POOLED and mode == "phy":
                limit = contexts["combined","False",ep]
                item = headroom(row, int(limit["available"]), TARGETS[ep])
                at_limit = pooled_value(row, item["context_ceiling_tp"], 0)
                if at_limit[2] != float(limit["max_f1"]):
                    raise ValueError("Conditional gain not reproduced")
                space.append(dict(endpoint=ep, prior_tp=row["tp"], prior_fp=row["fp"], **item,
                                  context_ceiling_f1=at_limit[2]))
            if min(a-b for a,b in zip(values(row), values(old))) < 0:
                raise ValueError("Negative real-panel delta requires investigation")
        if not all(0 <= float(focal[ep+"_F1"]) <= 1 for ep in ENDPOINTS):
            raise ValueError("Invalid endpoint")
        for tag,t,rank in [("minimum",.85,3.), ("stretch",.87,2.),
                  ("match_OF",float(other["mean_F1"]),float(other["mean_rank"]))]:
            cur = float(focal["mean_F1"])
            if mean(float(focal[k+"_F1"]) for k in ENDPOINTS) != cur:
                raise ValueError("Aggregate mismatch")
            r = float(focal["mean_rank"])
            placement.append(dict(mode=mode,target=tag,mean_f1=cur,threshold=t,
                    f1_met=(cur>t if tag=="stretch" else cur>=t),f1_gap=t-cur,mean_rank=r,
                    rank_threshold=rank,rank_met=r<=rank,rank_gap=r-rank))
    table(HERE/"R547_targets.tsv",targets)
    table(HERE/"R547_placement.tsv",placement)
    table(HERE/"R547_headroom.tsv",space)


if __name__ == "__main__":
    run()
