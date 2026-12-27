"""R862. Read every paired process, including the first failure in an incomplete pass."""
from itertools import groupby
import re

import allocation_audit as scheduler
from common import HERE,REC,digest,read
from panel import rows
from report import table
import stability as trial
from tree_qa import resources
from validation_register import records


def manifest():
    design = list(trial.plan())
    plan = records("R861_plan")
    if len(plan)!=16 or len({a["job"] for a in plan})!=16:
        raise ValueError("Lost process")
    for r,m in zip(plan,design,strict=True):
        if any(r[k]!=str(v) for k,v in m.items()) or r["tag"]!=m["run"].lower()+m["build"]:
            raise ValueError("Unplanned execution order")
    return plan


def scalar_match(summaries,parts):
    base, = records("R863_counts")
    expected = records("R863_parts")
    if len(summaries)!=2 or len(parts)!=104 or len(expected)!=52:
        raise ValueError("Incomplete scalar comparison")
    for i,r in enumerate(summaries):
        if str(i)!=r["repeat"] or any(r[k]!=base[k] for k in
                ("steps","tested","significant","norm","evalue")):
            raise ValueError("Different scalar summary")
        for a,b in zip(parts[52*i:52*(i+1)],expected,strict=True):
            if a["repeat"]!=str(i) or any(a[k]!=b[k] for k in ("step","count","start","raw")):
                raise ValueError("Different scalar scoring slice")


def paired(all_rows):
    if len(all_rows)!=16:
        raise ValueError("Unpaired sample")
    for p,group in groupby(all_rows,key=lambda x:x["pair"]):
        a,b = group
        if (a["build"]!=b["build"] or a["binary"]!=b["binary"] or a["source"]!=b["source"]
                or a["slot"]!="0" or b["slot"]!="1" or {a["builder"],b["builder"]}!=set(trial.ORDER)):
            raise ValueError("Unmatched builds")
        old,new = (a,b) if a["builder"]=="stock" else (b,a)
        yield dict(pair=p,build=a["build"],first=a["builder"],stock=old["status"],sentinel=new["status"],
                   stock_job=old["job"],sentinel_job=new["job"],
                   both_pass=int(old["passed"] and new["passed"]),delta=int(new["passed"])-int(old["passed"]))


def attempt(r,state):
    run,build,job,tag = (r[k] for k in ("run","build","job","tag"))
    root = REC/"results"/(run+"-"+build)
    log = REC/"logs"/f"{tag}-{job}.log"
    sched = scheduler.record(int(job),state,log,None)
    meta = read(root/"start.json")
    if (sched["requested_cpus"]!=4 or sched["requested_ram"]!="12G"
            or meta["inputs"]!=trial.signatures() or meta["dataset"]!=build
            or any(str(meta[k])!=v for k,v in r.items() if k!="tag")):
        raise ValueError("Unexpected builder or resources")
    text = log.read_text(errors="replace")
    j = resources(text)
    signals = re.findall(r"Command terminated by signal (\d+)",text)
    passed = sched["state"]=="COMPLETED"
    receipt = root/"verified.json"
    if (passed!=receipt.exists() or len(signals)>1 or
            sched["exit_signal"]!=str(signals[0] if signals else j["status"])+":0"):
        raise ValueError("Outcome not corroborated")
    signal = signals[0] if signals else ""
    suffix = "failure" if signal else "jobs"
    result = dict(run=run,dataset=build,job=job)
    if signal:
        result.update(signal=signal,printed_status=j.pop("status"))
    result.update(j)
    last = re.findall(r"^block (\d+) (\d+)$",text,re.M)
    phase = event_hash = changed = "NA"
    if passed:
        status = "verified"
        ticket = read(receipt)
        if (any(ticket[k]!=v for k,v in meta.items()) or len(last)!=104
                or any(digest(root/k)!=v for k,v in ticket["files"].items())
                or not {"steps.tsv","summary.tsv","stages.tsv","start.json"}<=set(ticket["files"])):
            raise ValueError("Unverified replay")
        info = list(rows(root/"summary.tsv"))
        scores = list(rows(root/"steps.tsv"))
        checks = list(rows(root/"stages.tsv"))
        scalar_match(info,scores)
        if (len(checks)!=832 or
                len({tuple(v[k] for k in checks[0] if k not in ("part","repeat","phase","point"))
                     for v in checks})!=1):
            raise ValueError("Unverified reference stability")
        result.update(sha256=digest(receipt))
    else:
        status = "signal_"+signal if signal else "command_error"
        result.update(sha256=digest(log))
        event = root/"event.json"
        if event.exists():
            data = read(event)
            status = "changed"
            phase = data["phase"]+"_"+data["point"]
            changed = ",".join(data["diff"])
            if not data["diff"] or last[-1]!=(str(data["repeat"]),str(data["part"])):
                raise ValueError("Uncorroborated event")
            event_hash = digest(event)
        elif (root/"disagreement.json").exists():
            data = read(root/"disagreement.json")
            status = "changed"
            phase = "score_"+data["stage"]
            changed = ",".join(data["changed"])
            event_hash = digest(root/"disagreement.json")
    last_pass,last_block = last[-1] if last else ("NA","NA")
    record = dict(**r,status=status,passed=int(passed),stage=phase,changed=changed,
                  last_rep=last_pass,last_block=last_block,record=run+"_"+suffix,
                  source=meta["source"],binary=meta["binary"],anchor=digest(root/"start.json"),
                  event=event_hash,outcome=result["sha256"],log=digest(log))
    return record,result


def collect(n=16,save=False):
    plan = manifest()[:n]
    allocation = dict(scheduler.scheduled([int(a["job"]) for a in plan]))
    attempts = [attempt(a,allocation[int(a["job"])]) for a in plan]
    cohort = [e for e,_ in attempts]
    for r in cohort:
        print(r["run"],r["status"],r["stage"],r["changed"],r["last_rep"],r["last_block"],flush=True)
    if save:
        contrasts = list(paired(cohort))
        for r,w in attempts:
            table(HERE/(r["record"]+".tsv"),[w])
        table(HERE/"R862_attempts.tsv",cohort)
        table(HERE/"R862_pairs.tsv",contrasts)
    return cohort


if __name__=="__main__":
    collect(save=True)
