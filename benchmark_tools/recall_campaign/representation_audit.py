"""R888: validate every packaging comparison against the stage-specific fingerprints."""
from collections import Counter
from itertools import product
import re

from common import HERE
from endpoint_tables import keyed
from report import table
import representation_summary as study
from validation_register import records


def fingerprint(row):
    fixed = ("raw","hits","edges","partition","calls")
    phy = study.PARTS[2:-2]
    needed = set(fixed)
    if row["mode"]=="phy":
        needed.update(phy)
        if row["arm"]=="recovery":
            needed.add("recovery")
    for k in ("raw","recovery",*study.PARTS):
        valid = re.fullmatch(r"[a-f0-9]{64}",row[k]) if k in needed else row[k]=="NA"
        if not valid:
            raise ValueError("Missing or invalid fingerprint")
    if int(row["files"])<8 or row["mode"]=="seq" and int(row["files"])!=8:
        raise ValueError("Wrong raw file count")


def change(a,b,record):
    raw = any(a[k]!=b[k] for k in ("raw","recovery"))
    if int(record["changed_bytes"])!=int(raw):
        raise ValueError("Wrong raw identity")
    changed = []
    for k in study.PARTS:
        x,y = a[k],b[k]
        if x==y=="NA":
            if record[k]!="NA":
                raise ValueError("Spurious science field")
            continue
        if "NA" in (x,y) or int(record[k])!=int(x!=y):
            raise ValueError("Wrong scientific identity")
        if x!=y:
            changed.append(k)
    if changed and not raw and record["kind"]=="one":
        raise ValueError("CPU interpretation different despite unchanged inputs and output")
    first = changed[0] if changed else ("bytes_only" if raw else "identical")
    return first,int("calls" in changed),int("partition" in changed)


def summarize(keys,items):
    for phase,mode,arm,kind in product(("final","additional_large"),study.MODES,study.ARMS,study.KINDS[1:]):
        subset = [x for x in items if (x["phase"],x["mode"],x["arm"],x["kind"])==(phase,mode,arm,kind)]
        target = keys[phase,mode,arm,kind]
        if (len(subset)!=int(target["paired"]) or
                any(sum(r[k] for r in subset)!=int(target[k]) for k in ("calls","partition"))):
            raise ValueError("Different stage denominators")
        size = Counter(r["earliest"] for r in subset)
        for name in ("identical","bytes_only",*study.PARTS):
            if size[name]:
                values = [x for x in subset if x["earliest"]==name]
                yield dict(phase=phase,mode=mode,arm=arm,kind=kind,earliest=name,n=len(values),
                           calls=sum(v["calls"] for v in values),partition=sum(v["partition"] for v in values),
                           same_f_changed=sum(v["same_f_changed"] for v in values),
                           abs_dP=max(v["abs_dP"] for v in values),abs_dF=max(v["abs_dF"] for v in values))


def run():
    _,scores,changes = study.population()
    records_ = keyed(records("R783_artifacts"),*study.KEY)
    if set(scores)!=set(records_):
        raise ValueError("Nonmatching artifact inventory")
    for k,r in records_.items():
        fingerprint(r)
        if any(scores[k][f]!=r[f] for f in ("dataset","seed","phase","condition","calls")):
            raise ValueError("Unbound predictions")
    items = []
    for key,contrast in changes.items():
        case,kind,mode,arm,role = key
        current = records_[key[:-1]]
        prior = records_[case,"matched" if role=="packaging" else kind,
                         mode,arm if role=="packaging" else "control"]
        first,calls,groups = change(prior,current,contrast)
        if role=="packaging":
            dp,df = abs(float(contrast["dP"])),abs(float(contrast["dF"]))
            items.append(dict(phase=current["phase"],mode=mode,arm=arm,kind=kind,earliest=first,
                         calls=calls,partition=groups,same_f_changed=int(calls and df<1e-12),
                         abs_dP=dp,abs_dF=df))
    prior = keyed(records("R784_overview"),"panel","mode","arm","kind")
    result = list(summarize(prior,items))
    if sum(r["n"] for r in result)!=len(items):
        raise ValueError("Incomplete comparisons")
    table(HERE/"R888_first.tsv",result)


if __name__=="__main__":
    run()
