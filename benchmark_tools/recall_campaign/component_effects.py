"""R955. Score preserved packets; report costs of gating against the original vacant offer."""
from common import HERE
from component_limit import BASE,ORDER,QFO,RATES
from donor_effects import evaluate
from endpoint_tables import keyed
from report import table
from validation_register import records


def results():
    audit = keyed(records("R953_audit"),"rule")
    start = keyed(records("R938_scores",rule=BASE),"endpoint")
    checks = keyed(records("R953_checks"),"rule","endpoint")
    scores = keyed(records("R953_scores"),"rule","endpoint")
    units = keyed(records("R953_units"),"rule","endpoint","unit")
    summary,detail,windows = evaluate(ORDER,61952,"span_clear",audit,checks,scores,units,
                                      dict.fromkeys(ORDER,1),("components",))
    limits = keyed(records("R954_limits"),"rule")
    for r in summary:
        if (r["kind"]=="observed" and r["no_loss"] and
                r["delta_mean"]>float(limits["pairs_limit",]["delta_mean"])+1e-14):
            raise ValueError("Guarded profile above its exact feasible maximum")
        if r["delta_mean"]>float(limits["perfect_pairs",]["delta_mean"])+1e-14:
            raise ValueError("Above individual ceiling")
    for row in detail:
        if row["endpoint"] not in QFO or row.pop("steps")!=1:
            raise ValueError("Wrong number of filters")
        baseline = start[row["endpoint"],]
        if row["kind"]=="observed":
            after = scores[row["rule"],row["endpoint"]]
            for k in ("tp","fp"):
                n = int(baseline["added_"+k])-int(after["added_"+k])
                if n<0:
                    raise ValueError("Impossible retained acts")
                row["excluded_"+k] = n
            for k in RATES:
                row["vs_vacant_"+k] = row[k]-float(baseline[k])
    return summary,detail,windows


def run():
    for name,content in zip(("panel","effects","paired"),results(),strict=True):
        table(HERE/("R955_"+name+".tsv"),content)


if __name__=="__main__":
    run()
