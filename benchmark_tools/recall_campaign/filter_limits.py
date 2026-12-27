"""R677. Verify nested primary experiments and quantify downstream displacement."""
import os
import sys
from statistics import mean,median

import filter_bound as trial
from common import HERE,REC,digest,read,write
from endpoint_tables import keyed
from panel import rows
from report import table

review = trial.baseline.baseline
ARMS = tuple(trial.ARMS.values())
PAIRS = (("base","one"),("base","all"),("one","all"))
VALUES = ("precision","recall","f1","coverage")
COSTS = ("candidates","hits","cpu_s","wall_s","max_process_kib")
ADDITIONS = ("added_tp","added_fp","lost_tp","removed_fp","retained_tp","retained_fp",
             "added_also_new_direct","added_despite_no_direct","added_previously_direct",
             "new_direct_true","new_direct_false","eligible_new_direct_true")


def directed(scores,owners):
    return {tuple(sorted((x,y))) for x,y in scores if owners[x]!=owners[y]}


def movements(old,new,a,b,truth):
    if not a<=b:
        raise ValueError("Not nested")
    added = (new-old)&truth
    gains = b-a
    z = review.delta(old,new,truth)
    z.update(added_also_new_direct=len(added&gains),added_despite_no_direct=len(added-b),
             added_previously_direct=len(added&a),new_direct_true=len(gains&truth),
             new_direct_false=len(gains-truth),eligible_new_direct_true=len((gains&truth)-old))
    if z["added_tp"]!=sum(z[k] for k in ADDITIONS[6:9]):
        raise ValueError("Inconsistent addition counts")
    return z


def verify(folder,case,prepared,stamp,arm,mode,index):
    name = case["case"]
    path = folder/name/mode
    q = read(path/"status.json")
    proof,keys,extra,obs = trial.require(path,case,q,prepared,arm,mode)
    if proof!=stamp["proofs"][name][mode]:
        raise ValueError("Different evidence")
    totals = index.pop((name,mode))
    if arm!=totals["arm"] or any(totals[k]!=("NA" if v is None else str(v))
                         for k,v in {**q,**extra}.items()):
        raise ValueError("Different reported results")
    truth = {tuple(sorted(p)) for p in prepared[1]["ortholog_pairs"]}
    owners = prepared[3]
    accepted = keys is not None
    edges = directed(obs,owners)
    row = dict(case=name,condition=case["condition"],seed=case["seed"],mode=mode,arm=arm,
             status=q["status"],true=len(truth),direct_tp=len(edges&truth),direct_fp=len(edges-truth),
             **{k:float(totals[k]) for k in COSTS})
    if accepted:
        if keys!=review.pairs(path,mode,owners):
            raise ValueError("Wrong calls")
        summary = review.counts(keys,truth,owners)
        if any(abs(q[k]-summary[k])>1.e-14 for k in (*VALUES,"tp","fp","fn")):
            raise ValueError("Inconsistent native scores")
        met = read(path/"metrics.json")
        search = met["stages"]["search"]
        if (float(totals["search_s"])!=search["wall_s"]
                or float(totals["search_cpu_s"])!=search["user_cpu_s"]+search["system_cpu_s"]
                or float(totals["rss_gib"])!=met["peak_process_tree_rss_gib"]
                or int(totals["candidates"])!=met["counts"]["search_candidates"]):
            raise ValueError("Inconsistent cost")
        row.update(**summary,search_cpu_s=float(totals["search_cpu_s"]),
             search_s=float(totals["search_s"]),rss_gib=float(totals["rss_gib"]))
    return row,keys,obs,edges,truth


def paired(data,tag):
    for left,right in PAIRS:
        a,x,hits1,direct1,truth = data[left]
        b,y,hits2,direct2,truth2 = data[right]
        if truth!=truth2 or not hits1.items()<=hits2.items() or a["candidates"]>b["candidates"]:
            raise ValueError("Non-nested hit scores or inconsistent reference")
        if x is None or y is None:
            continue
        z = movements(x,y,direct1,direct2,truth)
        n = z["added_tp"]+z["added_fp"]
        yield dict(**tag,reference=left,alternative=right,**z,
             marginal_precision=z["added_tp"]/n if n else None,
             **{"d_"+k:b[k]-a[k] for k in VALUES})


def per_shard(idx,data,pin):
    shard = f"p{idx}"
    arms = {}
    for prefix,arm in trial.ARMS.items():
        path = REC/"results"/(prefix+"-"+shard)
        stamp = trial.source(path)
        if (stamp["arm"]!=arm or stamp["cohort"]!=pin or stamp["dataset"]!=shard
                or len(set(stamp["cores"]))!=4 or stamp["script"]!=digest(trial.__file__)):
            raise ValueError("Wrong trial")
        records = keyed(rows(path/"attempts.tsv"),"case","mode")
        if len(records)!=14:
            raise ValueError("Incomplete shard")
        arms[arm] = path,stamp,records
    results,changes = [],[]
    for item,case in data[7*idx:7*idx+7]:
        prep = trial.cli.case_inputs(item,"validation")
        early = {}
        for mode in trial.MODES:
            tag = dict(mode=mode,case=case["case"],condition=case["condition"],seed=case["seed"])
            verified = {}
            for arm,(path,stamp,records) in arms.items():
                v = verify(path,case,prep,stamp,arm,mode,records)
                if (early.setdefault(arm,v[2])!=v[2] or
                        (arm=="all" and v[0]["candidates"]!=int(case["exhaustive"]))):
                    raise ValueError("Inconsistent early search")
                results.append(v[0])
                verified[arm] = v
            changes.extend(paired(verified,tag))
    hashes = {path.name:digest(path/"verified.json") for path,_,_ in arms.values()}
    return results,changes,hashes


def treatment(records):
    ok = [r for r in records if r["status"]=="complete"]
    if not records:
        raise ValueError("Empty cohort")
    valid = {k:mean(r[k] for r in ok) if ok else None for k in VALUES}
    # Do not assign a precision to a method that reported nothing.
    adjusted = {"attempt_"+k:sum(r[k] for r in ok)/len(records) for k in ("recall","f1","coverage")}
    totals = {"all_"+k:sum(r[k] for r in records) for k in (*COSTS[:-1],"direct_tp","direct_fp")}
    return dict(attempts=len(records),complete=len(ok),**valid,**adjusted,**totals,
            max_process_kib=max(r["max_process_kib"] for r in records),
            max_complete_rss_gib=max((r["rss_gib"] for r in ok),default=None))


def summary(results,changes):
    subsets = sorted({r["condition"] for r in results})
    indexed = keyed(results,"mode","condition","seed","arm")
    keyed(changes,"mode","condition","seed","reference","alternative")
    if len(subsets)!=7 or len(indexed)!=210:
        raise ValueError("Incomplete design")
    performance,comparisons = [],[]
    for m in trial.MODES:
        for c in ["all",*subsets]:
            valid = lambda r:r["mode"]==m and c in ("all",r["condition"])
            included = [r for r in results if valid(r)]
            delta = [r for r in changes if valid(r)]
            size = 35 if c=="all" else 5
            for arm in ARMS:
                d = [r for r in included if r["arm"]==arm]
                if len(d)!=size:
                    raise ValueError("Mismatched cohort size")
                performance.append(dict(mode=m,condition=c,arm=arm,**treatment(d)))
            for a,b in PAIRS:
                def selected(arm):
                    return [indexed[m,r["condition"],r["seed"],arm] for r in change]
                change = [r for r in delta if (r["reference"],r["alternative"])==(a,b)]
                left,right = selected(a),selected(b)
                n = len(change)
                expected = sum(r["status"]==indexed[m,r["condition"],r["seed"],b]["status"]=="complete"
                               for r in included if r["arm"]==a)
                if n!=expected:
                    raise ValueError("Unpaired scores")
                d = {"d_"+k:mean(r["d_"+k] for r in change) if n else None for k in VALUES}
                costs = {k+"_median_ratio":median(y[k]/x[k] for x,y in zip(left,right)) if n else None
                          for k in (*COSTS,"search_cpu_s","rss_gib")}
                shifts = {k:sum(r[k] for r in change) for k in ADDITIONS}
                added = shifts["added_tp"]+shifts["added_fp"]
                comparisons.append(dict(mode=m,condition=c,reference=a,alternative=b,paired=n,
                    **d,precision_down=sum(r["d_precision"]<0 for r in change),
                    f1_down=sum(r["d_f1"]<0 for r in change),**shifts,
                    marginal_precision=shifts["added_tp"]/added if added else None,**costs))
    return performance,comparisons


def run(label,pin):
    trial.baseline.cli.builds()
    cases = trial.load(pin)
    results,changes,stamps = [],[],{}
    for i in range(5):
        r,c,h = per_shard(i,cases,pin)
        results.extend(r)
        changes.extend(c)
        stamps.update(h)
    performance,comparisons = summary(results,changes)
    dest = REC/"results"/label
    dest.mkdir()
    files = {}
    for k,v in zip(("scores","changes","performance","paired"),(results,changes,performance,comparisons)):
        f = dest/(k+".tsv")
        table(f,v)
        files[f.name]=digest(f)
    write(dest/"verified.json",dict(dataset="all",job=os.environ["SLURM_JOB_ID"],script=digest(__file__),
            sources=stamps,files=files,cohort=pin))


if __name__=="__main__":
    run(*sys.argv[1:])
