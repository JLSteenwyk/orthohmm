"""R871. Read back exact-decision conflicts independently of any method's implementation."""
from math import fsum, isclose
from re import fullmatch

from common import HERE
from endpoint_tables import keyed
from group_limits import fscore
from report import table
from validation_register import records


FIELDS = ("tp","fp","fn","forced_fp","already_called_fp","omitted_negative","omitted_positive")


def summarize(arm,observations,units):
    work = keyed(observations,"unit")
    if set(work)!=set(units):
        raise ValueError("Incomplete tree reference")
    scores = []
    for key,r in work.items():
        ref = units[key]
        h = [int(r[k]) for k in FIELDS]
        t,f,n,forced,called,extra,other = h
        if (min(h)<0 or t+n!=int(ref["positive"]) or t+other>int(ref["cross"])
                or forced>int(ref["forced_negative"]) or forced!=called+extra or called>f
                or any(not fullmatch("[0-9a-f]{64}",r[k]) for k in ("cross_tp_signature","closure_signature"))):
            raise ValueError("Inconsistent forcing")
        scores.append(((t+2)/(t+f+4),(t+2)/(t+n+4)))
    totals = {k:sum(int(r[k]) for r in observations) for k in FIELDS}
    p,v = (round(fsum(col)/len(col),8) for col in zip(*scores))
    if (any(totals[k]!=int(arm[k]) for k in ("tp","fp","fn"))
            or any(not isclose(float(arm[k]),x,abs_tol=1e-12,rel_tol=0) for k,x in
                   zip(("precision","recall","f1"),(p,v,fscore(p,v))))):
        raise ValueError("Independent readback changed")
    conflicts = sum(bool(int(r["omitted_negative"])+int(r["omitted_positive"])) for r in observations)
    if arm["configuration"]=="OrthoHMM2-Seq" and conflicts:
        raise ValueError("Contradiction for disjoint partition")
    return dict(configuration=arm["configuration"],arm=arm["arm"],endpoint=arm["endpoint"],
                precision=p,recall=v,f1=fscore(p,v),units=len(work),units_violating=conflicts,
                disjoint_excluded=int(conflicts>0),**totals)


def run():
    all_rows = records("R868_outputs")
    if len(all_rows)!=228:
        raise ValueError("Missing comparison")
    results = []
    for endpoint in ("SwissTrees","TreeFam-A"):
        units = keyed(records("R867_units",endpoint=endpoint),"unit")
        scores = keyed(records("R827_scores",endpoint=endpoint),"configuration","arm")
        if len(scores)!=12:
            raise ValueError("Missing arm")
        for (k,a),score in sorted(scores.items()):
            selected = [r for r in all_rows if
                        (r["configuration"],r["arm"],r["endpoint"])==(k,a,endpoint)]
            results.append(summarize(score,selected,units))
    table(HERE/"R871_closure.tsv", results)


if __name__=="__main__":
    run()
