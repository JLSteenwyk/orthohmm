"""R654. Reproduce same-mode contrasts from the compact audited set counts."""
from collections import Counter,defaultdict

import numpy as np

from common import HERE,REC,digest,read
from confirmation_summary import MEASURES,bootstrap,read_scores
from endpoint_tables import keyed
from final_scores import check
from panel import rows
from report import table
from screen_report import cost


PANELS = {"final":("R149","R150",10,7),"additional_large":("R151","R152",5,2)}
MODES = {"seq":"R651","phy":"R652"}
CODES = [state+"_"+format(bits,"03b") for state in ("true","false")
         for bits in range(int(state=="false"),8)]


def collect():
    root = REC/"results"/"R653-all"
    m = read(root/"verified.json")
    if (m["code"]!=digest(HERE/"sim_compare_audit.py") or
        m["lock"]!=next(rows(HERE/"R650_jobs.tsv"))["sha256"] or
        set(m["files"])!={"jobs.tsv","scores.tsv","overlap.tsv"} or
        any(digest(root/f)!=v for f,v in m["files"].items())):
        raise ValueError("Incorrect joint audit receipt")
    table(HERE/"R653_jobs.tsv",[dict(run="R653",dataset="all",**cost(root/"verified.json"))])
    for f in ("scores","overlap"):
        table(HERE/f"R653_{f}.tsv",list(rows(root/f"{f}.tsv")))
    for method in MODES.values():
        jobs = [r for r in rows(root/"jobs.tsv") if r["run"].startswith(method)]
        if [r["run"] for r in jobs]!=[method+"p"+str(i) for i in range(8)]:
            raise ValueError("Unconfirmed job")
        table(HERE/f"{method}_jobs.tsv",jobs)


def events(record,arm,truth):
    if arm not in (0,1,2):
        raise ValueError("Unknown method")
    pattern = [(key,int(record[key])) for key in CODES]
    if any(n<0 for key,n in pattern):
        raise ValueError("Negative event count")
    tp,fp = [sum(n for key,n in pattern if key.startswith(state) and key[-3:][arm]=="1")
             for state in ("true","false")]
    if sum(n for key,n in pattern if key.startswith("true"))!=truth:
        raise ValueError("Reference events disagree")
    return tp,fp,truth-tp


def counts(metrics,record):
    truth = int(metrics[2]["eligible_true_pairs"])
    cross = int(metrics[2]["cross_species"])
    for i,r in enumerate(metrics):
        tp,fp,fn = events(record,i,truth)
        expected=dict(tp=tp,fp=fp,fn=fn,predicted_pairs=tp+fp,precision=tp/(tp+fp),
                      recall=tp/truth,f1=2*tp/(tp+fp+truth),false_negative_rate=fn/truth,
                      false_positive_rate=fp/(cross-truth))
        for k,v in expected.items():
            check(r[k],v)
    return {k:int(record[k]) for k in CODES}


def contrasts(name,mode,active,joint,old):
    control,selected,n,k = PANELS[name]
    base,recovery = (read_scores(run,mode) for run in (control,selected))
    seeds = sorted({s for s,c in base})
    conditions = sorted({c for s,c in base})
    order = [(s,c) for s in seeds for c in conditions]
    if (len(seeds),len(conditions))!=(n,k) or set(order)!=set(base) or set(base)!=set(recovery):
        raise ValueError("Unpaired inputs")
    cases = defaultdict(list)
    for s,c in order:
        key = str(s),c,mode
        r,overlap = active.pop(key),joint.pop(key)
        if (any(r[attr]!=overlap[attr] for attr in ("index","batch","phase","input_digest","truth"))
            or r["phase"]!=name or r["status"]!="0" or r["truth"]!=base[s,c]["truth_sha256"]
            or r["truth"]!=recovery[s,c]["truth_sha256"]):
            raise ValueError("Case drift")
        arms = (base[s,c],recovery[s,c],r)
        partition = counts(arms,overlap)
        cases[s].append((c,arms,partition))
    stats,shared = [],[]
    for subset in ["all"]+conditions:
        groups = [[(a,z) for c,a,z in cases[s] if subset in ("all",c)] for s in seeds]
        tag = dict(panel=name,mode=mode,condition=subset,seeds=n,conditions=len(groups[0]))
        inventory = Counter()
        for g in groups:
            for _,z in g:
                inventory.update(z)
        shared.append(dict(**tag,**inventory))
        tensors = [np.array([[[float(arm[idx][m]) for m in MEASURES] for arm,_ in g]
                        for g in groups]) for idx in range(3)]
        if subset=="all":
            # Replay R166 separately to guard against averaging over cases as if independent.
            control_stats = bootstrap(*tensors[:2])
            for j,metric in enumerate(MEASURES):
                previous = old.pop((name,mode,metric))
                for key,values in control_stats.items():
                    check(previous[key],values[j])
        for i,label in enumerate(("control","recovery")):
            paired = bootstrap(tensors[2],tensors[i])
            for j,metric in enumerate(MEASURES):
                outcomes = paired["selected"][j],paired["control"][j]
                diffs = tensors[i][:,:,j]-tensors[2][:,:,j]
                stats.append(dict(**tag,arm=label,metric=metric,OrthoHMM2=outcomes[0],
                     OrthoFinder3=outcomes[1],delta=paired["delta"][j],low=paired["low"][j],
                     high=paired["high"][j],negative_seeds=paired["decrease_seeds"][j],
                     positive_cases=int((diffs>0).sum()),tied_cases=int((diffs==0).sum()),
                     negative_cases=int((diffs<0).sum()),
                     deletion_low=paired["deletion_low"][j],deletion_high=paired["deletion_high"][j]))
    return stats,shared


def run():
    scores,overlaps = (keyed(rows(HERE/f"R653_{f}.tsv"),"seed","condition","mode")
                       for f in ("scores","overlap"))
    old = keyed(rows(HERE/"R166_clusters.tsv"),"panel","mode","metric")
    plan = keyed(rows(HERE/"R650_plan.tsv"),"seed","condition","mode")
    if set(plan)!=set(scores) or len(plan)!=160:
        raise ValueError("Incomplete comparator panel")
    for key,d in plan.items():
        if any(scores[key][k]!=d[k] for k in ("index","batch","input_digest","truth","phase")):
            raise ValueError("Unregistered plan")
    result,shared = [],[]
    for name in PANELS:
        for mode in MODES:
            detail,events_ = contrasts(name,mode,scores,overlaps,old)
            result.extend(detail)
            shared.extend(events_)
    if scores or overlaps or old or len(shared)!=22:
        raise ValueError("Unused case data")
    table(HERE/"R654_contrasts.tsv",result)
    table(HERE/"R654_shared.tsv",shared)


if __name__=="__main__":
    run()
