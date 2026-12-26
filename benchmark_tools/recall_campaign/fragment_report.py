"""R304. Re-read attempted R303 results; contrast by matched seed, not by pair."""
import os
import sys

import fragment_runs as run
from fragment_runs import ARMS,CONDITIONS,CONTEXT,SEEDS,SHARDS
import numpy as np

from common import REC,WORKING,digest,read,write,timed
from panel import rows
from report import table

MODES = ("seq","phy")
BINS = ("neither","one","both","affected","all")
KEYS = [(c,a) for c in CONTEXT for a in ARMS]
CONTRASTS = {
    "clean_control":(1,0,0,0),"clean_recovery":(0,1,0,0),
    "censored_control":(0,0,1,0),"censored_recovery":(0,0,0,1),
    "clean_change":(-1,1,0,0),"censored_change":(0,0,-1,1),
    "control_penalty":(-1,0,1,0),"recovery_penalty":(0,-1,0,1),
    "interaction":(1,-1,-1,1),
}


def visits(source,seed,condition,meta,base,expected):
    name = f"{condition}_{seed}"
    prepared = run.prepare(base[condition,seed],meta)
    root = source/name
    checks = read(root/"checks.json")
    seen,hits,aligned = {},{},{}
    for context,arm in KEYS:
        for mode in MODES:
            key = f"{context}_{arm}_{mode}"
            reused = (context,arm)==("clean","control")
            if reused:
                path,result = run.original(name,mode)
            else:
                path = run.folder(root,context,arm,mode)
                result = read(root/(key+".json"))
            if (context,arm)==("clean","recovery"):
                run.validate_clean(name,mode,result)
            control = expected.pop((name,context,arm,mode))
            fields = dict(**result,context=context,arm=arm,reused=reused,checks=digest(root/"checks.json"))
            if any(control[k]!=("NA" if v is None else str(v)) for k,v in fields.items()):
                raise ValueError("R303 row changed")
            receipt,pairs = run.audit(path,mode,result,prepared[context])
            if receipt!=checks[key] or receipt["hits"]!=seen.setdefault(context,receipt["hits"]):
                raise ValueError("Readback or search differs")
            if context not in hits:
                cp = path/"out"/WORKING/"high_sensitivity_checkpoint"
                names = (cp/"gene_names.txt").read_text().splitlines()
                q,t = [np.load(cp/f"hit_{s}.npy") for s in ("queries","targets")]
                if set(names)!=set(prepared[context][3]) or q.shape!=t.shape:
                    raise ValueError("Invalid hit sets")
                hits[context] = {tuple(sorted((names[i],names[j]))) for i,j in zip(q,t)}
            aligned[mode,context,arm] = (result,pairs)
    _,truth,_,owners,_ = prepared["clean"]
    refs = {tuple(sorted(pair)) for pair in truth["ortholog_pairs"]}
    if (len(refs)!=len(truth["ortholog_pairs"]) or any(owners[x]==owners[y] for x,y in refs)
            or len(checks)!=len(aligned)):
        raise ValueError("Unexpected universe")
    return refs,hits,aligned,meta[name]["mask"]


def strata(pairs,mask):
    classified = [set() for _ in range(3)]
    for a,b in pairs:
        classified[(a in mask)+(b in mask)].add((a,b))
    return dict(zip(BINS,[*classified,classified[1]|classified[2],pairs]))


def counts(truth,hits,calls,clean,control):
    tp = truth&calls
    fp = calls-truth
    stats = dict(predicted=len(calls),tp=len(tp),fp=len(fp),fn=len(truth-tp),
                 precision=len(tp)/len(calls) if calls else None,recall=len(tp)/len(truth),
                 f1=2*len(tp)/(len(calls)+len(truth)),
                 direct_tp=len(tp&hits),indirect_tp=len(tp-hits))
    for ref,prefix in ((clean,"vs_clean"),(control,"vs_control")):
        if ref is not None:
            stats.update({prefix+"_gained_tp":len(tp-ref),prefix+"_lost_tp":len((truth&ref)-calls),
                          prefix+"_new_fp":len(fp-ref),prefix+"_removed_fp":len((ref-truth)-calls)})
    return stats


def score_case(condition,seed,truth,hits,aligned,mask):
    scores = []
    marked = {k:strata(p,mask) if p is not None else {} for k,(_,p) in aligned.items()}
    for scope,actual in strata(truth,mask).items():
        for (mode,context,arm),(result,pairs) in aligned.items():
            direct = hits[context]&actual
            row = dict(condition=condition,seed=seed,mode=mode,scope=scope,context=context,arm=arm,
                       status=result["status"],positives=len(actual),hit=len(direct),
                       hit_recall=len(direct)/len(actual),hit_loss=len((hits["clean"]&actual)-direct),
                       hit_gain=len(direct-hits["clean"]))
            if pairs is not None:
                row.update(counts(actual,direct,marked[mode,context,arm][scope],
                              marked[mode,"clean",arm].get(scope),marked[mode,context,"control"].get(scope)))
                scored = ("tp","fp","fn","precision","recall","f1")
                if scope=="all" and any(abs(row[k]-result[k])>1e-14 for k in scored):
                    raise ValueError("Inconsistent pair score")
            scores.append(row)
    return scores


def readback(index,sha,meta,base):
    source = REC/f"results/R303-p{index}"
    proof = read(source/"verified.json")
    inputs = read(source/"inputs.json")
    if (proof["parent"]!=sha or proof["dataset"]!=f"p{index}" or inputs["parent"]!=sha
            or inputs["tools"]!=run.panel.identity() or inputs["source"]!=digest(run.__file__)
            or inputs["index"]!=index or len(inputs["cpus"])!=4
            or any(digest(source/k)!=v for k,v in proof["files"].items())):
        raise ValueError("R303 provenance")
    lookup = {(r["case"],r["context"],r["arm"],r["mode"]):r for r in rows(source/"scores.tsv")}
    batch = []
    if len(lookup)!=len(list(rows(source/"scores.tsv"))):
        raise ValueError("Duplicate attempts")
    for seed in SEEDS[index::SHARDS]:
        for condition in CONDITIONS:
            details = visits(source,seed,condition,meta,base,lookup)
            batch.extend(score_case(condition,seed,*details))
    if lookup:
        raise ValueError("Unconsumed attempts")
    return batch,digest(source/"verified.json")


def paired(values,weights,draws):
    """Identified bounds use each missing metric's support, including paired interactions."""
    values = np.asarray(values,float)
    weights = np.asarray(weights,float)
    use = weights!=0
    values,weights = values[:,use],weights[use]
    if np.isinf(values).any() or np.any((values<0)|(values>1)):
        raise ValueError("Metrics must be bounded by zero and one")
    missing = np.isnan(values)
    observed = np.nan_to_num(values)@weights
    low = observed+missing@np.minimum(weights,0)
    high = observed+missing@np.maximum(weights,0)
    complete = ~np.any(missing,axis=1)
    valid = observed[complete]
    result = dict(attempted=len(values),complete=len(valid),lower=float(low.mean()),upper=float(high.mean()))
    if len(valid):
        result.update(mean=float(valid.mean()),increased=int(np.sum(valid>0)),decreased=int(np.sum(valid<0)))
    if len(valid)>=2:
        change = valid[draws[len(valid)]].mean(axis=1)
        result.update(lo=float(np.quantile(change,.025)),hi=float(np.quantile(change,.975)))
    return result,[(v if ok else None,l,h) for ok,v,l,h in zip(complete,observed,low,high)]


def summary(scores):
    rng = np.random.default_rng(61125)
    draws = {n:rng.integers(n,size=(20_000,n)) for n in range(2,len(SEEDS)+1)}
    calls = {(r["mode"],r["scope"],r["seed"],r["condition"],r["context"],r["arm"]):r for r in scores}
    if len(calls)!=len(scores) or len(calls)!=len(MODES)*len(BINS)*len(SEEDS)*len(CONDITIONS)*len(KEYS):
        raise ValueError("Missing or duplicate scores")
    intervals,individual = [],[]
    for mode in MODES:
        for scope in BINS:
            for metric in ("hit_recall","precision","recall","f1"):
                values = np.array([[calls[mode,scope,s,c,u,v].get(metric)
                                    for c in CONDITIONS for u,v in KEYS] for s in SEEDS],float)
                for label,w in CONTRASTS.items():
                    for condition,(a,b) in zip((*CONDITIONS,"divergent_minus_baseline"),((1,0),(0,1),(-1,1))):
                        hdr = dict(mode=mode,scope=scope,metric=metric,contrast=label,condition=condition)
                        weights = np.concatenate([a*np.array(w),b*np.array(w)])
                        result,details = paired(values,weights,draws)
                        intervals.append(dict(**hdr,**result))
                        individual.extend(dict(**hdr,seed=s,change=v,lower=l,upper=h)
                                          for s,(v,l,h) in zip(SEEDS,details))
    return intervals,individual


def triggers(intervals):
    for r in intervals:
        if r["condition"] not in CONDITIONS:
            continue
        key = (r["scope"],r["metric"],r["contrast"])
        limit = {("all","f1","censored_change"):-.005,("all","recall","censored_change"):-.01,
                 ("affected","recall","recovery_penalty"):-.05}.get(key)
        if limit is not None:
            yield dict(**r,limit=limit,trigger=r.get("mean",1)<=limit,robust=r["upper"]<=limit)


def run_report(dest,sha):
    meta = run.manifest(sha)
    cases = run.panel.cases()
    dest.mkdir()
    scores,sources,clock = [],{},{}
    for index in range(SHARDS):
        with timed(clock,f"read_{index}"):
            block,sources[index] = readback(index,sha,meta,cases)
            scores.extend(block)
    with timed(clock,"summarize"):
        intervals,individual = summary(scores)
        table(dest/"scores.tsv",scores)
        table(dest/"intervals.tsv",intervals)
        table(dest/"paired.tsv",individual)
        table(dest/"triggers.tsv",list(triggers(intervals)))
    if run.manifest(sha)!=meta:
        raise ValueError("Parent changed")
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset="dev",clock=clock,
          sources=sources,parent=sha,code=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run_report(REC/"results"/sys.argv[1],sys.argv[2])
