"""R875. Verify label-informed disjoint examples without turning them into benchmark entries."""
from itertools import product
from math import fsum

from common import HERE
from endpoint_tables import keyed
from group_limits import fscore, UNITS
from report import table
from standalone_check import stamp
from validation_register import records


def score(endpoint,observations,labels):
    data = keyed(observations,"unit")
    if set(data)!=set(labels) or len(data)!=UNITS[endpoint]:
        raise ValueError("Incomplete family set")
    counts = []
    for key in sorted(data):
        r = data[key]
        t,f,n = (int(r[k]) for k in ("tp","fp","fn"))
        if t+n!=int(labels[key]["positive"]) or t>int(labels[key]["cross"]) or min(t,f,n)<0:
            raise ValueError("Invalid counts")
        counts.append((t,f,n))
    if endpoint=="VGNC":
        (t,f,n), = counts
        p,r = t/(t+f) if t+f else 0.,t/(t+n)
    else:
        p,r = (round(fsum((a[0]+2)/(a[0]+a[j]+4) for a in counts)/len(counts),8) for j in (1,2))
    a,b,c = (sum(column) for column in zip(*counts))
    return dict(tp=a,fp=b,fn=c,precision=p,recall=r,f1=fscore(p,r),
                count_digest=stamp([[float(t),float(f),float(n),1.] for t,f,n in counts]))


def check(scope,rule,protected,arm,scores):
    totals = {k:sum(r[k] for r in scores) for k in ("tp","fp")}
    if (int(arm["positives"])!=totals["tp"] or int(arm["negatives"])!=totals["fp"] or
            not 0<=int(arm["kept_components"])<=int(scope["components"]) or
            not 0<=int(arm["singletons"])<int(arm["groups"])<=int(scope["proteins"])):
        raise ValueError("Inconsistent joint example")
    if (rule=="all" and (totals["tp"]!=int(scope["cross_labels"]) or totals["fp"]!=int(scope["joint_forced"]))
            or rule=="clean" and not protected and totals["fp"]
            or rule=="four" and not protected and totals["tp"]<4*totals["fp"]
            or protected and (int(arm["prior_positive_not_called"]) or
                              totals["tp"]<int(scope["true_retained_min"]))):
        raise ValueError("Violation of feasibility rule")


def run():
    arms = keyed(records("R874_arms"),"rule","protect")
    profiles = keyed(records("R874_profiles"),"rule","protect","endpoint")
    source, = records("R874_scope")
    if (len(arms)!=6 or len(profiles)!=18 or len(records("R874_units"))!=120
            or arms["all","0"]["assignment"]!=arms["all","1"]["assignment"]):
        raise ValueError("Missing or inconsistent examples")
    out = []
    for rule,keep in product(("all","clean","four"),("0","1")):
        arm = arms[rule,keep]
        trial = []
        for endpoint in UNITS:
            unit = keyed(records("R867_units",endpoint=endpoint),"unit")
            obs = records("R874_units",rule=rule,protect=keep,endpoint=endpoint)
            result = score(endpoint,obs,unit)
            recorded = profiles[rule,keep,endpoint]
            if any(str(v)!=recorded[k] for k,v in result.items()):
                raise ValueError("Score or unit-vector mismatch")
            limit, = records("R869_limits",endpoint=endpoint)
            if (result["f1"]>float(limit["f1_upper"])+1e-12 or
                    result["fp"]+result["fn"]<int(limit["min_errors"])):
                raise ValueError("Disjoint assignment violates necessary bound")
            record = dict(rule=rule,protect=int(keep),endpoint=endpoint,**result)
            for series in ("control","recovery"):
                ref, = records("R827_scores",configuration="OrthoHMM2-Seq",arm=series,endpoint=endpoint)
                gains = [result[k]-float(ref[k]) for k in ("precision","recall","f1")]
                if series=="recovery" and keep=="1" and (gains[1]<0 or
                        rule=="clean" and (gains[0]<0 or result["fp"]>int(ref["fp"]))):
                    raise ValueError("Violation of protected label set")
                record.update({f"delta_{k}_{series}":v for k,v in zip(("precision","recall","f1"),gains)})
                if gains[0]>=0:
                    bound, = records("R869_guards",configuration="OrthoHMM2-Seq",arm=series,endpoint=endpoint)
                    if result["recall"]>float(bound["recall_upper_at_precision"])+1e-12:
                        raise ValueError("Incompatible precision-conditioned recall")
            trial.append(record)
        check(source,rule,int(keep),arm,trial)
        out.extend(trial)
    table(HERE/"R875_examples.tsv",out)


if __name__=="__main__":
    run()
