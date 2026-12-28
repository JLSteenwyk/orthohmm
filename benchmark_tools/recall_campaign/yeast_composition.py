"""R1028. Recover the stratum margins, then partition micro precision exactly."""
from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement
from math import comb

from common import HERE
from endpoint_tables import keyed
from report import table
from validation_register import check, records


SIDES = ("positive","negative")
BINS = tuple(a+"_"+n for a in SIDES for n in ("many","one"))
MOVES = {"retained":("retained_tp","retained_fp"),
         "added":("added_tp","added_fp"),"removed":("lost_tp","removed_fp")}


def require(value,detail):
    if not value:
        raise ValueError(detail)


def recalculate(data):
    """Twice FP is an integer endpoint count. Do not halve individual errors here."""
    pairs = keyed(data,"first","second")
    require(set(pairs)==set(combinations_with_replacement(BINS,2)),"endpoint classes")
    totals = {name:Counter() for name in BINS}
    burden = []
    for move,(t,f) in MOVES.items():
        count = Counter()
        for (a,b),r in pairs.items():
            hit,wrong = int(r[t]),int(r[f])
            require(hit>=0 and wrong>=0 and (not hit or (a==b and a.endswith("_many"))),"invalid pair type")
            totals[a][t] += hit
            totals[a][f] += wrong
            totals[b][f] += wrong
            count["tp"] += hit
            count["fp"] += wrong
            negative = int(a.startswith("negative"))+int(b.startswith("negative"))
            single = int(a.endswith("_one"))+int(b.endswith("_one"))
            count[("two_positive","crossing","two_negative")[negative]] += wrong
            count[("no_singleton","one_singleton","two_singletons")[single]] += wrong
        burden.append(dict(move=move,**{k:count[k] for k in (
            "tp","fp","two_positive","crossing","two_negative","no_singleton","one_singleton","two_singletons")},
            touching_negative=count["fp"]-count["two_positive"],touching_singleton=count["fp"]-count["no_singleton"]))
    return totals,burden


def pillar_counts(units,profiles,scope,mode):
    totals = {name:Counter() for name in BINS}
    for u in units:
        number = int(u[scope])
        if not number:
            require(scope=="drop_pillar","absent pillar")
            continue
        entry = profiles[str(number),]
        genes = int(entry["genes"])
        require(genes>0 and u["positive"] in ("1","0"),"stratum")
        tag = "positive" if u["positive"]=="1" else "negative"
        r = totals[tag+("_one" if genes==1 else "_many")]
        r["pillars"]+=1
        r["genes"]+=genes
        r["truth"]+=comb(genes,2)
        for k,fields in (("tp",("retained_tp","added_tp","lost_tp")),
                         ("fp2",("retained_fp","added_fp","removed_fp"))):
            c,a,b = (int(entry[mode+"_"+arm+"_"+k]) for arm in ("common","control","recovery"))
            require(0<=c<=min(a,b) and (k=="fp2" or max(a,b)<=comb(genes,2)),"common refinement")
            for field,n in zip(fields,(c,b-c,a-c)):
                r[field]+=n
    return totals


def rates(counts):
    result = {}
    for arm,t,f in (("control","lost_tp","removed_fp"),("recovery","added_tp","added_fp")):
        hits = counts["retained_tp"]+counts[t]
        errors = Fraction(counts["retained_fp"]+counts[f],2)
        require(hits+errors>0,"undefined precision")
        result[arm] = (hits,errors,hits/(hits+errors))
    return result


def reconcile(rows,scope,mode,counts):
    for _,(a,b) in MOVES.items():
        require(counts[a]==int(rows[a]) and counts[b]==2*Fraction(rows[b]),"transition margin")
    for arm,(tp,fp,precision) in rates(counts).items():
        score, = records("R1015_scores",mode=mode,scope=scope,arm=arm)
        require(tp==int(score["tp"]) and fp==Fraction(score["fp"]) and
                counts["truth"]==int(score["positive_pairs"]) and counts["pillars"]==int(score["pillars"])
                and counts["genes"]==int(score["genes"]),"published totals")
        check(precision,score["precision"],"precision")


def difference(by):
    merged = sum(by.values(),Counter())
    base = rates(merged)
    within = mix = Fraction(0)
    details = []
    for side in SIDES:
        arm = rates(by[side])
        a,b = ("control","recovery")
        w,x = [sum(arm[k][:2])/sum(base[k][:2]) for k in (a,b)]
        p,q = arm[a][2],arm[b][2]
        local = (w+x)*(q-p)/2
        change = (p+q)*(x-w)/2
        within += local
        mix += change
        details.append(dict(screen=side,pillars=by[side]["pillars"],truth=by[side]["truth"],
                            control_share=float(w),recovery_share=float(x),control_precision=float(p),
                            recovery_precision=float(q),within=float(local),composition=float(change)))
    old,new = base["control"][2],base["recovery"][2]
    require(within+mix==new-old,"precision identity")
    return details,dict(control=float(old),recovery=float(new),within=float(within),
                        composition=float(mix),delta=float(new-old))


def run():
    raw = records("R1027_pairs")
    units = records("R1015_units")
    profiles = keyed(records("R1015_profiles"),"profile")
    controls = keyed(records("R1015_changes"),"scope","mode")
    require(len(raw)==40 and len(units)==10250,"registered universes")
    burden,parts,shifts = [],[],[]
    for scope in ("full","drop_pillar"):
        for mode in ("seq","phy"):
            key = dict(scope=scope,mode=mode)
            totals,summary = recalculate([r for r in raw if r["scope"]==scope and r["mode"]==mode])
            estimated = pillar_counts(units,profiles,scope,mode)
            for cat,record in totals.items():
                require(all(estimated[cat][k]==n for k,n in record.items()),("endpoint mismatch",key,cat))
            by = {s:estimated[s+"_one"]+estimated[s+"_many"] for s in SIDES}
            reconcile(controls[scope,mode],scope,mode,by["positive"]+by["negative"])
            if scope=="full":
                for s in SIDES:
                    name = "screen_"+s
                    reconcile(controls[name,mode],name,mode,by[s])
            subs,result = difference(by)
            original, = records("R1016_effects",**key,metric="precision",reference="control")
            check(result["delta"],original["delta"],"pooled change")
            burden.extend(dict(**key,**r) for r in summary)
            parts.extend(dict(**key,**r) for r in subs)
            shifts.append(dict(**key,**result))
    table(HERE/"R1028_burden.tsv",burden)
    table(HERE/"R1028_strata.tsv",parts)
    table(HERE/"R1028_precision.tsv",shifts)


if __name__=="__main__":
    run()
