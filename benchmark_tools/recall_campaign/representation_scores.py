"""R783. Back-map raw predictions, validate implementation and locate representation effects."""
from collections import defaultdict
import os
import sys

from common import digest,read,task_cpus,write
from report import table
from representation_runs import BASE,INPUTS,rep,sim,src,stock
import representation_runs as runs
import representation_keys as keyed


FIELDS = ("tp","fp","fn","predicted_pairs","groups","singletons","fragmented","merged")
KEY = ("case","kind","mode","arm")
STAGES = ("hits","edges","candidates","guide","aligned","unrooted","rooted","events","partition","calls")


def role(r):
    return tuple(r[k] for k in KEY)


def old_index():
    labels = {}
    for r in sim.rows("R716b_counts"):
        if r["arm"]=="orthofinder":
            continue
        k = rep.identity(r),r["mode"],"control" if r["arm"]=="original" else "recovery"
        if k in labels or r["arm"] not in ("original","recovery"):
            raise ValueError("Ambiguous archived score")
        labels[k] = r
    out = {}
    for phase,(control,recovery) in rep.pairs.RUNS.items():
        for arm,tag in (("control",control),("recovery",recovery)):
            for r in sim.rows(tag+"_scores"):
                k = r["case"],r["mode"],arm
                prev = labels[k]
                if (k in out or prev["phase"]!=phase or any(r[f]!=prev[f] for f in FIELDS)
                        or r["status"]!="complete"):
                    raise ValueError("Unmatched archived counts")
                out[k] = dict(**r,calls=prev["calls"])
    if len(out)!=320 or set(out)!=set(labels):
        raise ValueError("Incomplete control")
    return out


def prior_checks(source,expected,raw,group,current):
    if source!="matched":
        return {}
    return dict(archive_counts=int(all(current[k]==int(expected[k]) for k in FIELDS)),
                archive_calls=int(current["calls"]==expected["calls"]),
                archive_output=int(raw==expected["output_sha256"]),
                archive_groups=int(group==expected["group_sha256"]))


def attempt(p,run,source,entry):
    d = read(p/"attempt.json")
    mode,arm = d["mode"],d["arm"]
    if ({k:str(v) for k,v in d.items()}!=run or runs.receipt(p)!=run["reported"]
            or run["case"]!=rep.identity(entry) or run["kind"]!=entry["kind"]
            or run["phase"]!=entry["phase"] or run["seed"]!=entry["seed"]
            or run["condition"]!=entry["condition"]):
        raise ValueError("Stale attempt or receipt")
    n = 1 if entry["kind"]=="one" else 4
    command = src.command(source,p,n,mode,arm)
    command[0] = str(stock.APP/"venv/bin/python")
    settings = read(p/"execution.json")
    if (read(p/"command.json")!=command or settings["input_digest"]!=entry["observed"]
            or settings["map"]!=entry["mapping"] or len(set(settings["affinity"]))!=n
            or settings["commit"]!=stock.release()["app"] or d["cpus"]!=n
            or settings["leiden"]!=read(stock.APP/"verified.json")["audit"]["leiden"]
            or settings["threads"]!=dict(OMP_NUM_THREADS=str(n),NUMBA_NUM_THREADS=str(n),
                                         OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1")):
        raise ValueError("Unmatched installation, command or input")
    if d["status"]=="failed" and d["code"]!=0:
        return False
    if d["status"]!="complete" or d["code"]:
        raise ValueError("Undeclared CLI status")
    runs.metrics(read(p/"metrics.json"),mode,arm,n)
    return True


def observe(p,run,input_data,ref,expected):
    owners,remap = input_data
    mode,arm = run["mode"],run["arm"]
    out = p/"out"
    products = src.products(out,mode,arm)
    groups,predicted,stamp = rep.pairs.infer(out,owners,arm,mode)
    keys,back,calls = keyed.recover(out,mode,remap,owners,groups,predicted)
    group_file = out/src.WORK/"orthohmm_edges_clustered.txt"
    clustered = [r.split() for r in group_file.read_text().splitlines()]
    if keyed.partition(clustered,{v:k for k,v in remap["genes"].items()})!=keys["partition"]:
        raise ValueError("Work and final partitions differ")
    scores = rep.pairs.score(calls,back,ref)
    if scores["calls"]!=keys["calls"]:
        raise ValueError("Changed re-encoded calls")
    prior = prior_checks(run["kind"],expected,stamp,digest(group_file),scores)
    label = {k:run[k] for k in ("phase","seed","condition",*KEY)}
    score = dict(**label,**scores,**prior)
    artifact = dict(**label,files=products["file_count"],raw=products["scientific_files"],
                    recovery=products["evidence"],**keys)
    return score,artifact,calls


def compare(first,second,truth,contrast):
    old,prior,previous = first
    new,item,current = second
    if (old["case"]!=new["case"] or old["mode"]!=new["mode"] or
            (contrast=="packaging" and (old["arm"]!=new["arm"] or old["kind"]!="matched")) or
            (contrast=="recovery" and (old["arm"]!="control" or new["arm"]!="recovery"
                                       or old["kind"]!=new["kind"]))):
        raise ValueError("Mismatched comparison")
    added,lost = current-previous,previous-current
    tp,fp = len(added&truth),len(added-truth)
    lost_tp,lost_fp = len(lost&truth),len(lost-truth)
    if (old["tp"]+tp-lost_tp!=new["tp"] or old["fp"]+fp-lost_fp!=new["fp"]):
        raise ValueError("Inconsistent change")
    stages = {k:int(item[k]!=prior[k]) if k in item else None for k in STAGES}
    fields = {k:new[k] for k in ("phase","seed","condition",*KEY)}
    return dict(**fields,contrast=contrast,
                changed_bytes=int((item["raw"],item["recovery"])!=(prior["raw"],prior["recovery"])),
                **stages,added_tp=tp,added_fp=fp,lost_tp=lost_tp,lost_fp=lost_fp,
                dP=new["precision"]-old["precision"],dR=new["recall"]-old["recall"],
                dF=new["f1"]-old["f1"])


def case(root,all_rows,logs,archive):
    entry = all_rows[0]
    reference = rep.pairs.labels(rep.root(entry,BASE),entry)
    collected = {}
    for row in all_rows:
        source,owners,remap = rep.audit(row,BASE,INPUTS)
        for mode in src.MODES:
            for arm in src.ARMS:
                key = (rep.identity(row),row["kind"],mode,arm)
                path = runs.path(root,row,mode,arm)
                if attempt(path,logs[key],source,row):
                    collected[key[1:]] = observe(path,logs[key],(owners,remap),reference,
                                                 archive[key[0],mode,arm])
    comparisons = []
    for (kind,mode,arm),test in collected.items():
        baseline = collected.get(("matched",mode,arm))
        control = collected.get((kind,mode,"control"))
        if kind!="matched" and baseline is not None:
            comparisons.append(compare(baseline,test,reference[1],"packaging"))
        if arm=="recovery" and control is not None:
            comparisons.append(compare(control,test,reference[1],"recovery"))
    return list(collected.values()),comparisons


def run(name,parent,expected):
    if runs.signature()!=expected or task_cpus()!=1:
        raise ValueError("Different driver or CPU allocation")
    target = BASE/name
    target.mkdir()
    part = int(name.split("-p")[1])
    root = BASE/parent
    stamp = root/"verified.json"
    proof = read(stamp)
    if (proof["dataset"]!=f"p{part}" or proof["installation"]!=digest(stock.APP/"verified.json")
            or proof["driver"]!=expected or proof["source"]!=digest(INPUTS/"verified.json")
            or digest(root/"attempts.tsv")!=proof["files"]["attempts.tsv"]):
        raise ValueError("Unlinked R782 outputs")
    cases = defaultdict(list)
    for row in runs.panel(part):
        cases[rep.identity(row)].append(row)
    logs = list(runs.src_file(root/"attempts.tsv"))
    by_key = {role(r):r for r in logs}
    if len(logs)!=len(by_key) or len(logs)!=20*len(cases):
        raise ValueError("Duplicated or missing trial")
    archive = old_index()
    performance,ledger,changes = [],[],[]
    for identifier,items in cases.items():
        outcomes,rows = case(root,items,by_key,archive)
        for score,record,_ in outcomes:
            performance.append(score)
            ledger.append(record)
        changes.extend(rows)
        print(identifier,len(outcomes),len(rows),flush=True)
    tables = {"scores.tsv":performance,"contrasts.tsv":changes,"artifacts.tsv":ledger}
    for key,items in tables.items():
        table(target/key,items)
    write(target/"verified.json",dict(dataset=f"p{part}",job=os.environ["SLURM_JOB_ID"],
          driver=digest(__file__),keys=digest(keyed.__file__),source=digest(stamp),
          files={k:digest(target/k) for k in tables}))


if __name__=="__main__":
    run(*sys.argv[1:])
