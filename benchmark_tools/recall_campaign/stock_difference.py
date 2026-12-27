"""R835. Check what actually differs in the failed stock Seq replay."""
import os
import sys

from common import HERE,REC,digest,read,write
from panel import rows
from report import table
import stock_graph as stock


def differences(control,observed,actual):
    a,b = control["counts"],observed["counts"]
    if (set(a)!=set(b) or observed["status"]!="complete" or control["status"]!="complete"
            or any(b[k]!=v for k,v in actual.items()) or observed["metadata"]["family_recovery"] is not True):
        raise ValueError("Unexpected command result")
    diff = {k:b[k]-a[k] for k in a.keys()-stock.EXCLUDE if a[k]!=b[k]}
    if diff!={"recovery_significant_hits":-1,"recovery_family_links":-1}:
        raise ValueError("Different discrepancy")
    return [dict(field=k,expected=a[k],observed=b[k],delta=b[k]-a[k])
            for k in sorted(a) if k.startswith("recovery_")]


def run(label):
    dest = REC/"results"/label
    dest.mkdir()
    stamp, = rows(HERE/"R743b_jobs.tsv")
    source = REC/"results/failed_110740_R743-qfo"
    seq = source/"seq"
    log = REC/"logs/r743qfor2-110740.log"
    if (stamp["job"]!="110740" or stamp["status"]!="1" or digest(log)!=stamp["sha256"]
            or "ValueError: Different biological counters" not in log.read_text()
            or (source/"verified.json").exists() or (source/"phy").exists()):
        raise ValueError("Different failure")
    prior = REC/"results/failed_110455_R743-qfo/seq"
    a,baseline,_ = stock.original("qfo","seq")
    pin, = rows(HERE/"R808_boundary.tsv")
    plan, observed = read(seq/"replay.json"),read(seq/"observed.json")
    if (plan["worker"]!=pin["worker"] or plan["worker"]!=digest(stock.WORKER)
            or plan["stock"]!=pin["stock"] or observed["stock"]!=pin["stock"]
            or plan["phy"] or plan["source"]!=str(a) or observed!=read(prior/"observed.json")):
        raise ValueError("Installation or inputs differ")
    stages = stock.stages(observed["passes"],"qfo")
    trees,local = stock.products(seq/"out",a,baseline)
    old = read(a/"metrics.json")
    stock.counters(old,read(prior/"metrics.json"),stock.counts(prior),False)
    delta = differences(old,read(seq/"metrics.json"),stock.counts(seq))
    if (trees or local!=8 or stock.fingerprint(seq)!=baseline["search"]
            or baseline["scientific_files"]!=pin["seq_product"]):
        raise ValueError("Changed primary or product")
    table(dest/"changes.tsv",delta)
    table(dest/"boundary.tsv",[dict(attempt=stamp["job"],status="excluded",source=baseline["source"],
         primary=baseline["search"],stock=pin["stock"],worker=pin["worker"],passes=len(stages),
         seq_files=local,product=baseline["scientific_files"],diagnosis="unresolved",parent=stamp["sha256"],
         metrics=digest(seq/"metrics.json"), child=digest(seq/"replay.log"))])
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset="qfo",script=digest(__file__),
          files={p.name:digest(p) for p in dest.glob("*.tsv")}))


if __name__=="__main__":
    run(sys.argv[1])
