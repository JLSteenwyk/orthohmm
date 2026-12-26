"""R457. Test lineage additions after protecting the matched-site projection."""
from collections import defaultdict
import os
import sys
import time

import numpy as np

import lineage_comparison as trial
import lineage_sites as sites
from common import HERE,REC,digest,timed,write
from panel import rows
from partial_review import source
from reference import Dataset,contains
from screen_combine import cache

prior = trial.prior
contrast = trial.contrast
CONTROL = {"A":("R441",contrast.POLICY["external"]),"L":("R455","any:strict:best")}


def prepare(d,g):
    meta, = (v for v in rows(HERE/"R456_jobs.tsv") if v["dataset"]==d.name)
    folder = REC/f"results/R456-{d.name}"
    original, = (v for v in rows(HERE/"R453_jobs.tsv") if v["dataset"]==d.name)
    record = source(folder,meta["sha256"])
    if (record["code"]!=digest(sites.__file__) or record["input"]!=original["sha256"] or
            record["method"]!=digest(sites.method.__file__)):
        raise ValueError("Invalid site contrast")
    z = trial.annotated(d,g)
    data = cache(d,"R456","sites")
    at = np.searchsorted(data["keys"],z["keys"])
    if not np.array_equal(data["keys"][at],z["keys"]):
        raise ValueError("Different panel")
    z["site"] = data["values"][at]
    earlier = trial.precedent.external(d,g)
    return earlier,z


def tests(z):
    old = z["prior"]
    accepted = contrast.site_mask(z["site"])
    n,_,_,_,strong,_ = z["site"].T
    direct = accepted&((strong>1)|(n==0))
    previous = z["rbh"]&z["strict"]
    for label,eligible in (("A",previous&False),("L",previous),("S",previous&accepted)):
        yield label,eligible
    for level,opposition in (("young",accepted),("direct",direct)):
        for mask,consistent in trial.agreement(z):
            for support,ok in trial.support(z):
                if support!="complete":
                    yield f"{level}:{mask}:{support}",(~old)&opposition&consistent&ok


def tiers(earlier,z):
    initial = contrast.short_external(earlier)&contrast.site_mask(earlier["site"])
    first = prior.rank(earlier)
    a = earlier["keys"][first[initial[first]]]
    order = trial.rank(z)
    matched = ~contains(np.sort(a),z["keys"])
    rules = dict(tests(z))
    def keys(mask):
        return z["keys"][order[mask[order]]]
    yield "L",keys(rules["L"]),0,0
    for arm in ("A","L","S"):
        extra = keys(rules[arm]&matched)
        base = a if arm=="A" else np.r_[a,extra]
        prefix = "A" if arm=="A" else "A+"+arm
        yield prefix,base,len(a),0
        for name,novel in rules.items():
            if name in ("A","L","S"):
                continue
            tail = keys(novel&matched)
            yield prefix+"+"+name,np.r_[base,tail],len(a),len(tail)


def projection(g,sp,keys):
    if not len(keys):
        return g.copy(),keys,0
    state = prior.merge.inventory(g,sp,keys)
    return prior.merge.selected(g,keys,state,np.arange(len(keys)),4)


def variants(g,sp,earlier,z,anchor):
    for label,keys,count,novel in tiers(earlier,z):
        w,c = time.monotonic(),time.process_time()
        if len(keys)!=len(np.unique(keys)):
            raise ValueError("Repeated nominee")
        groups,added,joins = projection(g,sp,keys)
        if label=="A":
            if not np.array_equal(anchor["groups"],groups) or not np.array_equal(anchor["external"],added):
                raise ValueError("Changed anchor")
        if label!="L" and not contains(added,anchor["external"]).all():
            raise ValueError("Lost a previously accepted anchor")
        yield label,groups,added,joins,dict(wall_s=time.monotonic()-w,cpu_s=time.process_time()-c,
                      proposed=len(keys),fixed=count,novel=novel,
                      selected_novel=int(contains(added,keys[-novel:]).sum()) if novel else 0)


def verify(name,path):
    controls = {(r["experiment"],r["endpoint"]):r for r in rows(path/"scores.tsv")}
    for code,(study,expected) in CONTROL.items():
        for r in rows(HERE/(study+"_scores.tsv")):
            if r["dataset"]!=name or r["experiment"]!=expected:
                continue
            now = controls[code,r["endpoint"]]
            for k in ("precision","recall","f1","tp","fp","fn","groups","extra_pairs","joins"):
                if now[k]!=r[k]:
                    raise ValueError(f"Changed {name} {code} {k}")


def choose(screen,data):
    details = defaultdict(dict)
    for r in data:
        if r["endpoint"] in details[r["experiment"]]:
            raise ValueError("Repeated endpoint")
        details[r["experiment"]][r["endpoint"]] = r
    base, = (float(r["mean_F1"]) for r in screen if r["experiment"]=="A")
    candidates = []
    for r in screen:
        label = r["experiment"]
        if label in CONTROL or r["advance"]!="True" or float(r["mean_F1"])<=base:
            continue
        found = details[label]
        if len(found)!=5 or set(found)!=set(details["A"]):
            raise ValueError("Incomplete eligibility test")
        if not any(int(found[k]["tp"])>int(details["A"][k]["tp"]) for k in found):
            continue
        if any(float(q["vs_selected_delta_"+k])<0 for q in found.values() for k in ("precision","recall","f1")):
            continue
        n = sum({v["dataset"]:int(v["extra_pairs"]) for v in found.values()}.values())
        candidates.append((-float(r["mean_F1"]),n,label))
    return min(candidates)[-1] if candidates else None


def run(name,dest):
    contrast.lock()
    prior.validate()
    if sum(float(r["max_gain"]) for r in rows(HERE/"R454_bounds.tsv") if r["channel"]=="novel")/5<.002:
        raise ValueError("Ineligible")
    dest.mkdir()
    clock = {}
    with timed(clock,"load"):
        d = Dataset(name)
        g = cache(d,"R135","phy")
        earlier,z = prepare(d,g)
        anchor = cache(d,"R442","candidate")
        original = prior.controls(d)[-1]["phy"]
    with timed(clock,"screen"):
        prior.score(d,dest,g,original,variants(g["groups"],d.sp,earlier,z,anchor))
        verify(name,dest)
    write(dest/"verified.json",dict(dataset=name,clock=clock,job=os.environ["SLURM_JOB_ID"],
            code=digest(__file__),study=digest(trial.__file__),site=digest(sites.__file__),
            files={"scores.tsv":digest(dest/"scores.tsv")}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
