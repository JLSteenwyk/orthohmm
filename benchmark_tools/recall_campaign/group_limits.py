"""R869. Outer bounds on disjoint partitions; not forecasts or achievable scores."""
from math import ceil, fsum
from statistics import fmean

from common import HERE
from endpoint_tables import keyed
from report import table
from validation_register import records


UNITS = {"VGNC":1, "SwissTrees":18, "TreeFam-A":1}
COSTS = {(1<<max(0,i),1<<max(0,-i)) for i in range(-6,7)}


def fscore(p,r):
    return 2*p*r/(p+r) if p+r else 0.


def charges(row,witnesses,profiles):
    key = row["endpoint"],row["unit"]
    limit,e = int(row["forced_negative"]),int(row["cross"])
    if (e<=0 or int(row["positive"])-int(row["within"])!=e or
            not 0<=int(row["overlap"])<=min(e,limit) or
            not 0<=int(row["implicated"])<=e):
        raise ValueError("Invalid exposure")
    bids = []
    for a,b in sorted(COSTS):
        j = (*key,str(a),str(b))
        w = witnesses.pop(j)
        g = profiles.pop(j)
        weight = int(w["total"])
        if (any(w[k]!=g[k] for k in ("certificate","total","witnesses")) or
                not 0<=int(w["used_fn"])<=a or not 0<=int(w["used_fp"])<=b or
                not 0<=weight<=min(a*e,b*limit) or
                weight>int(w["marked_fn"])*a or weight>int(w["marked_fp"])*b):
            raise ValueError("Unverified witness total")
        bids.append((a,b,weight))
    return bids


def coordinates(tp,fp,n,smooth):
    h = 2 if smooth else 0
    p = (tp+h)/(tp+fp+2*h) if tp+fp+h else 0.
    return p,(tp+h)/(n+2*h)


def choices(n,e,forced,terms,smooth):
    # For every possible count of missed eligible positives, minimize FP
    # optimistically. Omit choices already dominated by one at higher recall.
    best = -1.
    for missed in range(e+1):
        floor = (forced if missed==0 else
                 max(0,max((value-a*missed+b-1)//b for a,b,value in terms)))
        p,r = coordinates(e-missed,floor,n,smooth)
        if p>best:
            yield p,r
            best = p


def upper(value):
    return min(1.,ceil((value+1e-12)*1.e10)/1.e10)


def minimize(func,high):
    # Each trial is independently an upper bound. Stopping early can
    # make the inequality looser but cannot produce a false exclusion.
    low = 0.
    result = min(func(low),func(high))
    for _ in range(65):
        a = (2*low+high)/3
        b = (low+2*high)/3
        va,vb = func(a),func(b)
        result = min(result,va,vb)
        if va<vb:
            high = b
        else:
            low = a
    return upper(result)


def limits(options,smooth,guards):
    # Give both smoothed axes an outward allowance for eight-place rounding.
    padding = 5.01e-9 if smooth else 1e-13
    if len(options)==1:
        row, = options
        return (upper(max(fscore(p+padding,r+padding) for p,r in row)),
                [upper(max((r+padding for p,r in row if p+padding>=cut),default=0.))
                 for cut in guards])
    def support(a,b):
        return (fsum(max(a*p+b*r for p,r in row) for row in options)/len(options)
                + padding*(a+b))
    # F <= 2(t^2 P + (1-t)^2 R), by squaring tP-(1-t)R.
    cap = minimize(lambda t:support(2*t*t,2*(1-t)**2),1.)
    # At any P>=cut, R <= max(R + lambda*(P-cut)) for lambda>=0.
    guarded = [minimize(lambda w:support(w,1.)-w*cut,64.) if support(1.,0.)>=cut else 0.
               for cut in guards]
    return cap,guarded


def envelope(endpoint,rows,witness,profiles,methods):
    smooth = endpoint!="VGNC"
    if len(rows)!=UNITS[endpoint] or len(methods)!=4:
        raise ValueError("Incomplete cohort")
    panels, free, details = [],[],[]
    for row in rows:
        items = charges(row,witness,profiles)
        t,q,d = (int(row[k]) for k in ("positive","cross","forced_negative"))
        panels.append(list(choices(t,q,d,items,smooth)))
        free.append(coordinates(q,0,t,smooth))
        k, = [m for a,b,m in items if a==b==1]
        details.append(dict(endpoint=endpoint,unit=row["unit"],min_errors=k+t-q,
                       min_cross_errors=k,non_dominated=len(panels[-1])))
    guards = [float(r["precision"]) for r in methods]
    cap,alternatives = limits(panels,smooth,guards)
    def mean(values):
        return round(fmean(values),8) if smooth else fmean(values)
    p0 = mean([p for p,r in free])
    r0 = mean([r for p,r in free])
    p1 = mean([row[0][0] for row in panels])
    summary = dict(endpoint=endpoint,units=len(rows),
                   **{k:sum(int(r[k]) for r in rows) for k in
                     ("positive","cross","within","forced_negative","implicated")},
                   units_forced=sum(int(r["forced_negative"])>0 for r in rows),
                   min_errors=sum(r["min_errors"] for r in details),
                   min_cross_errors=sum(r["min_cross_errors"] for r in details),
                   precision_no_errors=p0,recall_max=r0,f1_no_errors=fscore(p0,r0),
                   precision_at_max_tp=p1,f1_at_max_tp=fscore(p1,r0),f1_upper=cap)
    if fscore(p1,r0)>cap or cap>fscore(p0,r0)+3e-8:
        raise ValueError("Outer bound failed")
    constraints = []
    for method,cut,value in zip(methods,guards,alternatives,strict=True):
        observed = float(method["recall"])
        gap = value-observed
        actual_error = int(method["fp"])+int(method["fn"])
        mode = method["configuration"]
        group = mode=="OrthoHMM2-Seq"
        if group and (gap < -1.e-12 or float(method["f1"])>cap or actual_error<summary["min_errors"]):
            raise ValueError("Disjoint assignment inconsistent with bound")
        constraints.append(dict(endpoint=endpoint,configuration=mode,arm=method["arm"],
                                disjoint=group,precision=cut,recall=observed,f1=float(method["f1"]),
                                fp_fn=actual_error,recall_upper_at_precision=value,
                                ceiling_minus_observed=gap,violates_recall_bound=gap < -1.e-12))
    return summary,details,constraints


def run():
    cols = ("endpoint","unit","fn_cost","fp_cost")
    witnesses = keyed(records("R870_verified"),*cols)
    profiles = keyed(records("R867_profiles"),*cols)
    summaries,details,contexts = [],[],[]
    for endpoint in UNITS:
        data = records("R867_units",endpoint=endpoint)
        inputs = [r for r in records("R827_scores",endpoint=endpoint)
                  if r["configuration"] in ("OrthoHMM2-Seq","OrthoHMM2-Phy")]
        if {(r["configuration"],r["arm"]) for r in inputs} != {
                (m,a) for m in ("OrthoHMM2-Seq","OrthoHMM2-Phy") for a in ("control","recovery")}:
            raise ValueError("Incomplete cohort")
        summary,detail,context = envelope(endpoint,data,witnesses,profiles,inputs)
        summaries.append(summary)
        details.extend(detail)
        contexts.extend(context)
    if witnesses or profiles:
        raise ValueError("Unknown profiles")
    table(HERE/"R869_limits.tsv",summaries)
    table(HERE/"R869_units.tsv",details)
    table(HERE/"R869_guards.tsv",contexts)


if __name__=="__main__":
    run()
