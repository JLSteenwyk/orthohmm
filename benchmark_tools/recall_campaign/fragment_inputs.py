"""Verify R303 receipts and recover exactly the evidence available to each clean/damaged run."""
from pathlib import Path
import numpy as np

import screen_risk as trial
import fragment_runs as run
from common import REC,HERE,WORKING,read,digest,read_groups,task_cpus,labels
from panel import rows
from stress_cli import validate


def cases():
    validate()
    receipt = read(REC/"results/R304-dev/verified.json")
    if (receipt["parent"]!=digest(run.PARENT/"verified.json") or
            receipt["code"]!=digest(HERE/"fragment_report.py") or
            digest(run.PARENT/"manifest.json")!=read(run.PARENT/"verified.json")["files"]["manifest.json"]):
        raise ValueError("Invalid original panel")
    info = read(run.PARENT/"manifest.json")
    base = run.panel.cases()
    for i in range(run.SHARDS):
        root = REC/f"results/R303-p{i}"
        record = read(root/"verified.json")
        if (receipt["sources"][str(i)]!=digest(root/"verified.json") or
                digest(run.__file__)!=read(root/"inputs.json")["source"] or
                any(digest(root/f)!=v for f,v in record["files"].items())):
            raise ValueError("Changed R303 shard")
        expected = {r["case"]:r["checks"] for r in rows(root/"scores.tsv")}
        for seed in run.SEEDS[i::run.SHARDS]:
            for condition in run.CONDITIONS:
                name = f"{condition}_{seed}"
                if expected.pop(name)!=digest(root/name/"checks.json"):
                    raise ValueError("Changed readback")
                inputs = run.prepare(base[condition,seed],info)
                yield root/name,inputs,info[name]["mask"]
        if expected:
            raise ValueError("Additional cases")


def arm(root,context,arm,mode,prepared):
    path = run.folder(root,context,arm,mode)
    key = path.name
    if (context,arm)==("clean","control"):
        path,result = run.original(root.name,mode)
    else:
        result = read(root/(key+".json"))
    receipt,pairs = run.audit(path,mode,result,prepared)
    if read(root/"checks.json")[key]!=receipt:
        raise ValueError("Different results")
    return path,pairs


def groups(path,ids):
    return labels(read_groups(path/"out/orthohmm_orthogroups.txt",ids,named=True),len(ids))


def pack(pairs,ids):
    return np.array(sorted(min(ids[x],ids[y])*len(ids)+max(ids[x],ids[y]) for x,y in pairs),np.int64)


def crossing(mode,g,keys):
    # Positive-paralogy calls may cross final phylogenetic groups (R176).
    n = len(g)
    outside = int(np.count_nonzero(g[keys//n]!=g[keys%n]))
    if mode=="seq" and outside:
        raise ValueError("Invalid sequence closure")
    return outside


def observation(root,prepared,context):
    start,_ = arm(root,context,"control","seq",prepared)
    cp = start/"out"/WORKING/"high_sensitivity_checkpoint"
    names,sp,x,y,s = trial.load_accuracy_checkpoint(cp)
    sp = np.asarray(sp,np.int32)
    ids = {g:i for i,g in enumerate(names)}
    files = sorted(p.name for p in (start/"input").iterdir())
    seq = groups(start,ids)
    store = trial.SequenceStore.from_fasta_directory(start/"input",files)
    lengths = np.zeros(len(names),np.int32)
    for _,gene,length in store.get_gene_lengths():
        lengths[ids[gene]] = length
    if (not np.all(lengths>0) or set(ids)!=set(prepared[3]) or
            {p.name:digest(p) for p in (start/"input").iterdir()}!=
            {Path(f["path"]).name:f["sha256"] for f in prepared[2]}):
        raise ValueError("Changed gene universe")
    genes,masks = trial.rec.representatives(seq,sp,lengths)
    extra,count = trial.mt.search(store,ids,sp,genes,masks,"BLOSUM62",1e-4,task_cpus())
    h = trial.rec.evidence.leaders(sp,(x,y,s),extra)
    check = dict(recovery_candidates=count,recovery_representatives=len(genes),
                 recovery_significant_hits=len(extra[0]))
    arms = {}
    for mode in ("seq","phy"):
        path,pairs = arm(root,context,"recovery",mode,prepared)
        if pairs is None:
            continue
        counters = read(path/"metrics.json")["counts"]
        if any(counters[k]!=v for k,v in check.items()):
            raise ValueError("Supplement changed")
        g = groups(path,ids)
        keys = pack(pairs,ids)
        crossing(mode,g,keys)
        arms[mode] = (g,keys)
    truth = pack(prepared[1]["ortholog_pairs"],ids)
    return start,names,sp,lengths,h,arms,truth,((x,y),extra[:2])
