"""R928. Single-guide exchange against the frozen panel. Work counts are not timings."""
from types import SimpleNamespace

import numpy as np

from bridge_panel import panel, projections
from common import HERE
from endpoint_tables import keyed, values
from exchange_summary import balance, counts, interval, N
from matched_frontiers import score
from report import table
from scores import flatten
from split_limit import PHY, QFO, RATES
from validation_register import records


LABEL = "single_guide"
FIELDS = ("trees","genes","residues","possible_pairs","largest","longest","oversize","oversize_residues")
SUMS = FIELDS[:4]+FIELDS[6:]
STAGES = ("anchor","donor","additional","intact","screened")


def coherent(r):
    n, c, w, p, a = (int(r[k]) for k in ("blocks","changed","intact","possible","blocks_accepted"))
    if not n>=c>=w>=p>=a>=0 or int(r["added"])<a or bool(a)!=bool(int(r["added"])):
        raise ValueError("Blocks do not balance")


def workloads(data, sample, count):
    """Evaluate nested subsets per input. Pool volumes but take maxima of sizes."""
    stages = STAGES+(("archival","bridge") if sample=="qfo" else ())
    if len(data)!=count:
        raise ValueError("Incomplete workloads")
    for trial in data:
        if set(trial)!=set(stages):
            raise ValueError("Missing work stage")
        for r in trial.values():
            if (int(r["oversize"])>int(r["trees"]) or int(r["oversize_residues"])>int(r["residues"])
                    or bool(int(r["oversize"]))!=(int(r["largest"])>int(trial["anchor"]["largest"]))):
                raise ValueError("Invalid oversize workload")
        for k in FIELDS:
            def v(name):
                return int(trial[name][k])
            if not (v("donor")>=v("additional")>=v("intact")>=v("screened")>=0
                    and v("anchor")>=0 and all(v("additional")>=v(s)>=0 for s in stages[5:])):
                raise ValueError("Non-nested workloads")
    total = {s:{k:(sum if k in SUMS else max)(int(r[s][k]) for r in data)
                for k in FIELDS} for s in stages}
    for s in stages:
        detail = dict(sample=sample,inputs=count,stage=s,**total[s])
        for baseline in ("anchor","additional"):
            for k in SUMS[:4]:
                denominator = total[baseline][k]
                detail[k+"_per_"+baseline] = total[s][k]/denominator if denominator else None
        yield detail


def broad():
    keys = ("taxa","seed")
    old = keyed(records("R793_scores",mode="phy",scope="full",policy="observed",arm="recovery"),*keys)
    new = keyed(records("R927_scores"),*keys)
    audit = keyed(records("R927_audit"),*keys)
    costs = keyed(records("R927_work"),*keys,"stage")
    seeds = sorted({seed for n,seed in old})
    if (len(seeds)!=8 or len(costs)!=80 or set(old)!={(t,j) for t in ("50","51") for j in seeds}
            or not old.keys()==new.keys()==audit.keys()):
        raise ValueError("Missing stress comparisons")
    draws = np.random.default_rng(61926).integers(0,8,(N,8))
    effects,details,work = [],[],[]
    for t in ("50","51"):
        sample = "stress"+t
        changes, inventory = [],[]
        for j in seeds:
            start,after,meta = old[t,j],new[t,j],audit[t,j]
            coherent(meta)
            point = balance(after,start,meta,True)
            if (int(after["groups"])>int(start["groups"]) or int(after["singletons"])>int(start["singletons"])
                    or int(after["genes"])!=int(start["genes"]) or float(after["coverage"])<float(start["coverage"])):
                raise ValueError("Not an additive stress comparison")
            change = np.subtract(point,values(start))
            changes.append(change)
            inventory.append({s:costs[t,j,s] for s in STAGES})
            delta = {"delta_"+k:float(after[k])-float(start[k])
                     for k in ("groups","singletons","merged","fragmented","coverage")}
            details.append(dict(sample=sample,seed=j,added=meta["added"],added_tp=after["added_tp"],
                                added_fp=after["added_fp"],**delta,
                                **{"delta_"+k:v for k,v in zip(RATES,change)}))
        arr = np.array(changes)
        effects.extend(interval(arr[draws].mean(axis=1),arr.mean(axis=0),8,61926,sample=sample))
        work.extend(workloads(inventory,sample,8))
    return details,effects,work


def measured():
    detail, = records("R926_audit")
    coherent(detail)
    costs = {s:r for (s,),r in keyed(records("R926_work"),"stage").items()}
    archived, = records("R798_trees")
    plan, = records("R795_plans",policy="no_large")
    timing, = records("R798_jobs")
    ref, = records("R922_audit",rule="block")
    if (int(detail["calls"])-int(detail["old_calls"])!=int(detail["added"])
            or int(detail["genes"])!=int(detail["old_genes"]) or float(detail["coverage"])<float(detail["old_coverage"])
            or any(int(detail[k])>int(detail["old_"+k]) for k in ("groups","singletons"))
            or int(costs["archival"]["trees"])!=int(archived["aligned"])
            or int(costs["additional"]["trees"])!=int(plan["from_unexpanded"])+int(archived["aligned"])
            or min(float(timing[k]) for k in ("job_wall_s","job_cpu_s","job_max_process_kib"))<=0
            or int(detail["bridge_trees"])!=int(costs["bridge"]["trees"])
            or any(detail["bridge_"+k]!=ref[field] for k,field in
                   (("added","added"),("membership","membership"),("pairs","pair_hash")))):
        raise ValueError("Inconsistent call or donor accounting")
    work = list(workloads([costs],"qfo",1))
    before = keyed(records("R668_scores",configuration=PHY,arm="recovery",dataset="qfo"),"endpoint")
    after = keyed(records("R926_scores"),"endpoint")
    units = keyed(records("R926_units"),"endpoint","unit")
    peers = keyed(records("R922_scores",rule="block"),"endpoint")
    if len(units)!=20 or len(before)!=3 or before.keys()!=after.keys() or before.keys()!=peers.keys():
        raise ValueError("Missing QfO comparison")
    points,effects = [],[]
    for ep in QFO:
        old,row,peer = before[ep,],after[ep,],peers[ep,]
        z = int(peer["unscored"])-int(peer["added_unscored"])
        result = balance(row,dict(old,unscored=z),detail)
        n = 18 if ep=="SwissTrees" else 1
        x,y = (np.array([[int(units[ep,str(j)][prefix+k]) for k in ("tp","fp","fn")]
                         for j in range(n)]) for prefix in ("old_",""))
        projections(x,y)
        ref = SimpleNamespace(name=ep,macro=ep!="VGNC")
        if (not 0<=z<=int(detail["old_calls"]) or not np.array_equal(x.sum(0),counts(old))
                or not np.array_equal(y.sum(0),counts(row)) or flatten(ref,x)!=values(old)
                or flatten(ref,y)!=result):
            raise ValueError("Endpoint readback")
        change = np.subtract(result,values(old))
        points.append(dict(rule=LABEL,kind="observed",endpoint=ep,**dict(zip(RATES,result))))
        if n>1:
            weights = np.random.default_rng(61925).multinomial(n,np.full(n,1/n),N)
            sims = score(ep,np.stack([x,y],axis=1),None,weights)
            effects.extend(interval(sims[:,1]-sims[:,0],change,n,61925,sample=ep))
    summary, = panel(points,(LABEL,),("observed",),LABEL)
    return summary,effects,work


def run():
    result,qfo,work = measured()
    detail,paired,sizes = broad()
    table(HERE/"R928_panel.tsv",[result])
    table(HERE/"R928_effects.tsv",qfo+paired)
    table(HERE/"R928_stress.tsv",detail)
    table(HERE/"R928_work.tsv",work+sizes)


if __name__=="__main__":
    run()
