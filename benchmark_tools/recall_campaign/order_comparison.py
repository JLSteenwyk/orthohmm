"""R503. Independent readback of paired band/offset/cyclic end-to-end trials."""
from collections import Counter
import os
import random
import sys
import numpy as np

import order_experiment as trial
from common import HERE,REC,WORKING,digest,read,timed,write
from panel import rows
from partial_review import source
from report import table

prior,cli=trial.baseline,trial.cli
design=prior.trial.design
ARM={"control":"R486","wide":"R499","offset":"R501","cyclic":"R502"}
SCRIPTS={"wide":("width_trial.py",),"offset":("offset_trial.py","displaced.py"),
         "cyclic":("cyclic_trial.py","displaced.py")}


def checkpoint(path):
    p=path/"out"/WORKING/"high_sensitivity_checkpoint"
    genes=(p/"gene_names.txt").read_text().splitlines()
    x,y,s=[np.load(p/f"hit_{k}.npy") for k in ("queries","targets","scores")]
    keys=x.astype(np.int64)*len(genes)+y
    loc=np.argsort(keys)
    if len(s)!=len(loc) or (np.diff(keys[loc])<=0).any() or not np.isfinite(s).all():
        raise ValueError("Duplicate or malformed hit")
    return genes,keys[loc],s[loc]


def check_hits(original,trial_hits,selective):
    genes,old,score=original
    labels,new,values=trial_hits
    ids=np.searchsorted(new,old)
    if labels!=genes or (ids==len(new)).any() or not np.array_equal(new[ids],old):
        raise ValueError("Initial hit lost")
    changed=int(np.count_nonzero(values[ids]!=score))
    if (selective and changed) or (values[ids]<score).any():
        raise ValueError("A locked score changed")
    return dict(old_hits=len(old),hits=len(new),changed_hits=changed,new_hits=len(new)-len(old))


def movement(a,b,truth,moved,origin):
    result=Counter()
    for label,keys in (("gain",b-a),("loss",a-b)):
        for x,y in keys:
            kind="tp" if (x,y) in truth else "paralog" if origin[x]==origin[y] else "between"
            result[label,kind,int(x in moved)+int(y in moved)]+=1
    return [dict(change=k,kind=l,affected=n,pairs=v) for (k,l,n),v in sorted(result.items())]


def loaders(ds,stamp):
    meta,roots,links={},{},{}
    for arm,run in ARM.items():
        index,=(r for r in rows(HERE/f"{run}_jobs.tsv") if r["dataset"]==ds)
        root=REC/f"results/{run}-{ds}"
        saved=source(root,index["sha256"])
        if saved["dataset"]!=ds or saved["source"]!=stamp or len(set(saved["cores"]))!=4:
            raise ValueError("Different input")
        if arm!="control":
            if (saved["code"]!=digest(trial.__file__) or saved["original"]!=links["control"]
                or saved["experiment"]!={f:digest(HERE/f) for f in SCRIPTS[arm]}):
                raise ValueError("Different intervention")
        meta[arm],roots[arm],links[arm]=saved,root,index["sha256"]
    return meta,roots,links


def treatment(arm,root,proof,prepared,mode):
    case,truth,_,owners,_=prepared
    key="recovery_"+mode if arm=="control" else mode
    path=root/case/key
    result=read(path/"status.json")
    receipt,calls=cli.audit(path,mode,result,prepared)
    check=checkpoint(path)
    if receipt!=proof["proofs"][case][key] or set(check[0])!=owners.keys():
        raise ValueError("Different evidence")
    if arm=="control":
        info=dict(candidates=None,rerouted=None)
    else:
        info=trial.verify_calls(path,24)
        if read(path/"command.json")["cmd"][1]!=str(HERE/SCRIPTS[arm][0]):
            raise ValueError("Wrong wrapper")
    stat=dict(**info,status=result["status"])
    if calls is None:
        return check,None,stat
    native=prior.pairs(path,mode,owners)
    score=prior.counts(native,set(map(tuple,truth["ortholog_pairs"])),owners)
    if calls!=native or any(result[k]!=score[k] for k in (*prior.MEASURES,"tp","fp","fn")):
        raise ValueError("Prediction changed")
    m=read(path/"metrics.json")["stages"]["search"]
    cost={k:result[k] for k in ("cpu_s","wall_s","max_process_kib")}
    stat.update(score,**cost,search_s=m["wall_s"],search_cpu_s=m["user_cpu_s"]+m["system_cpu_s"])
    return check,calls,stat


def readback(index):
    seed=design.SEEDS[index]
    cases,stamp=prior.trial.inputs(24,index)
    ds=f"x24p{index}"
    records,roots,links=loaders(ds,stamp)
    hist=read(design.ROOT/str(seed)/"histories.json")
    moved,_=design.mark(design.model.tree(24,random.Random(seed)),hist,seed)
    origin={g:h["index"] for h in hist for g in h["origins"]}
    scores,delta,movements=[],[],[]
    for item in (i for i in cases if i["taxa"]==24):
        prepared=trial.path_cli.case_inputs(item,"order")
        truth=set(map(tuple,prepared[1]["ortholog_pairs"]))
        if prepared[3].keys()!=origin.keys() or item["seed"]!=seed:
            raise ValueError("Different simulation design")
        hits={}
        for mode in ("seq","phy"):
            data,calls={},{}
            tag=dict(seed=seed,context=item["context"],mode=mode)
            for arm in ARM:
                chk,calls[arm],data[arm]=treatment(arm,roots[arm],records[arm],prepared,mode)
                if arm in hits:
                    check=check_hits(hits[arm],chk,True)
                    if check["new_hits"]:
                        raise ValueError("Different Seq and Phy HMM inputs")
                hits[arm]=chk
                stats=check_hits(hits["control"],chk,arm!="wide")
                scores.append(dict(**tag,arm=arm,**stats,**data[arm]))
            if len({data[k]["candidates"] for k in SCRIPTS})!=1:
                raise ValueError("Different prefilters")
            for arm in SCRIPTS:
                for ref in (("control",) if arm=="wide" else ("control","wide")):
                    if calls[ref] is None or calls[arm] is None:
                        continue
                    t=dict(**tag,arm=arm,against=ref)
                    a,b=data[ref],data[arm]
                    changes=prior.delta(calls[ref],calls[arm],truth)
                    d={"d_"+k:b[k]-a[k] for k in prior.MEASURES}
                    ratio={k+"_ratio":b[k]/a[k] for k in ("cpu_s","wall_s","search_s","search_cpu_s",
                                                            "max_process_kib")}
                    delta.append(dict(**t,**changes,**d,**ratio))
                    if ref=="control":
                        movements.extend(dict(**t,**r) for r in
                             movement(calls[ref],calls[arm],truth,moved,origin))
    if len(scores)!=16:
        raise ValueError("Unexpected panel")
    return links,scores,delta,movements


def summary(delta):
    rng=np.random.default_rng(61125)
    reports=[]
    for ctx in prior.KINDS:
        for mode in ("seq","phy"):
            for arm in SCRIPTS:
                for against in (("control",) if arm=="wide" else ("control","wide")):
                    tag=dict(mode=mode,context=ctx,arm=arm,against=against)
                    rows_=[r for r in delta if all(r[k]==v for k,v in tag.items())]
                    if not rows_ or len({r["seed"] for r in rows_})!=len(rows_):
                        raise ValueError("Empty or duplicated histories")
                    rows_.sort(key=lambda r:r["seed"])
                    for k in rows_[0]:
                        if not k.startswith("d_") and not k.endswith("_ratio"):
                            continue
                        sample=[r[k] for r in rows_]
                        reports.append(dict(**tag,metric=k,n=len(sample),median=float(np.median(sample)),
                                            **prior.interval(sample,rng)))
    return reports


def run(dest):
    cli.builds()
    clock,inputs={},{}
    dest.mkdir()
    scores,delta,movements=[],[],[]
    for i in range(len(design.SEEDS)):
        with timed(clock,f"x24p{i}"):
            stamp,a,b,c=readback(i)
            inputs[i]=stamp
            scores.extend(a)
            delta.extend(b)
            movements.extend(c)
    reports=summary(delta)
    for name,records in (("scores",scores),("contrasts",delta),("intervals",reports),("movement",movements)):
        table(dest/f"{name}.tsv",records)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset="order",code=digest(__file__),
        clock=clock,sources=inputs,files={v.name:digest(v) for v in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
