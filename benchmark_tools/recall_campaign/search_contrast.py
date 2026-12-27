"""R594: read-only DIAMOND diagnostic against R003 probe pairs. No partner nomination."""
import os
from pathlib import Path
import sys

import numpy as np
from numba import njit

from common import HERE,REC,WORK,WORKING,digest,equivalent,frozen,read,timed,write
from report import table
from stages import checked

SOURCE = {
    "ob": ("9edb1bb8232e114e12a6199412dd45a31d740c8a1dcba36fcf05d2c58b23095b",
           "f63db25d57983dc9a026f5a78737d2870c2a03d9ef2170ff6c7850aaf83fa8d8"),
    "qfo": ("fcef19d9c745c5806197aa219dec1c89bd5d90082a35f24dadafa3422f461436",
            "acc53be068064f84336c699b15979982b7ef8c16bdbfcf4aa1606fbe159a829b")}
TAIL = "--very-sensitive --evalue 0.0001 --matrix BLOSUM62 --gapopen 11 --gapextend 1 --comp-based-stats 1 --masking 1 --max-target-seqs 0 --max-hsps 1 --outfmt 6 qseqid sseqid qlen slen score bitscore evalue".split()


def verify(path,meta):
    if meta["bytes"]!=path.stat().st_size or meta["sha256"]!=digest(path):
        raise ValueError(f"Changed {path.name}")


def verify_inputs(ds,root,plan,cp,trace):
    if (plan["diamond_version"]!="diamond version 2.1.11" or
            any(record["search"][-len(TAIL):]!=TAIL for record in plan["searches"])
            or len(plan["searches"])!=len(plan["inputs"])
            or plan["normalization"]!="DIAMOND raw score / sqrt(query_length * target_length), once only"):
        raise ValueError("Different search")
    paths = sorted((frozen(ds)/"input").iterdir())
    files = {Path(v["path"]).name:v for v in plan["inputs"]}
    if set(files)!={p.name for p in paths} or len(files)!=len(plan["inputs"]):
        raise ValueError("Different inputs")
    for p in paths:
        verify(p,files[p.name])
    verify(root/"gene_metadata.json",plan["gene_metadata"])
    mapped = read(root/"gene_metadata.json")
    names = (cp/"gene_names.txt").read_text().splitlines()
    if names!=sorted(mapped):
        raise ValueError("Different name dictionary")
    length = np.array([mapped[k]["length"] for k in names],np.int32)
    order = {p.name:i for i,p in enumerate(paths)}
    species = np.array([order[mapped[k]["species"]] for k in names],np.int32)
    original = np.load(cp/"gene_to_species.npy")
    if not equivalent(original,species) or not np.array_equal(length,trace["lengths"]):
        raise ValueError(f"Species or length mismatch: {np.sum(length!=trace['lengths'])} lengths")
    return original,length,len(paths)


def checkpoint(path,sha,expected=None):
    if digest(path/"manifest.json")!=sha:
        raise ValueError("Different checkpoint")
    record = read(path/"manifest.json")
    if not record["complete"] or record["schema_version"]!=1:
        raise ValueError("Uncommitted checkpoint")
    for k,meta in record["files"].items():
        verify(path/k,meta)
    if expected is not None:
        gene,sp = expected
        if (gene!=digest(path/"gene_names.txt") or
                not equivalent(sp,np.load(path/"gene_to_species.npy"))):
            raise ValueError("Changed gene or taxon mapping")
    x,y,w = [np.load(path/("hit_"+k+".npy"),mmap_mode="r") for k in ("queries","targets","scores")]
    if not (len(x)==len(y)==len(w)==record["hits"]):
        raise ValueError("Checkpoint length mismatch")
    return x,y,w


@njit(cache=True)
def probe_rank(x,y,q,t,w,sp,length):
    """Only look up prespecified directed probes, retaining lexical tie breaks."""
    rank = np.zeros(len(x),np.int64)
    ties = np.zeros(len(x),np.int64)
    total = np.zeros(len(x),np.int64)
    score = np.zeros(len(x),np.int64)
    for i in range(len(x)):
        a,b = x[i],y[i]
        lo = np.searchsorted(q,a)
        hi = np.searchsorted(q,a,side="right")
        pos = lo+np.searchsorted(t[lo:hi],b)
        found = pos<hi and t[pos]==b
        if found:
            v = w[pos]*np.sqrt(float(length[a])*length[b])
            if not np.isfinite(v) or v<=0 or abs(v-np.rint(v))>1.e-6:
                raise ValueError("Invalid raw score")
            score[i] = int(np.rint(v))
            rank[i] = 1
        for k in range(lo,hi):
            if k!=lo and t[k]<=t[k-1]:
                raise ValueError("Unsorted target IDs")
            if sp[t[k]]!=sp[b]:
                continue
            total[i] += 1
            if not found:
                continue
            raw = w[k]*np.sqrt(float(length[a])*length[t[k]])
            if not np.isfinite(raw) or raw<=0 or abs(raw-np.rint(raw))>1.e-6:
                raise ValueError("Noninteger rank source")
            higher = int(np.rint(raw))
            if higher>score[i] or (higher==score[i] and t[k]<b):
                rank[i] += 1
            if higher==score[i] and b!=t[k]:
                ties[i] += 1
    return rank,score,ties,total


@njit(cache=True)
def counts(q,t,sp,n):
    out = np.zeros((len(sp),n),np.int32)
    for i in range(len(q)):
        out[q[i],sp[t[i]]] += 1
    return out


def monotone(q):
    for start in range(0,len(q),2**22):
        if np.any(np.diff(q[start:start+2**22+1])<0):
            raise ValueError("Ordering")


def readback(a,b):
    rank,score,_,total = a
    rt,st,_,limit = b
    keep = (rank>0)&(rank<=100)
    if (np.any(rt!=rank*keep) or np.any(st!=score*keep)
            or np.any(limit!=np.minimum(total,100))):
        raise ValueError("Top 100 is not reproducible")


def run(ds,dest):
    dest.mkdir()
    clock = {}
    folder = WORK/(ds+"_sequence_search_control_v1")
    numeric = WORK.parent/"results"/(ds+"_sequence_numeric_v1")
    plan,converted = folder/"manifest.json",numeric/"manifest.json"
    with timed(clock,"frozen_inputs"):
        if (digest(plan),digest(converted))!=SOURCE[ds]:
            raise ValueError("Unrecognized comparison")
        if ds=="qfo":
            adm = read(HERE.parent/"results/qfo_sequence_numeric_admission_20260918.json")
            if not adm["numeric_equivalence"] or adm["conversion"]["sha256"]!=digest(converted):
                raise ValueError("Different numeric archive")
        else:
            adm = read(HERE.parent/"results/ob_sequence_numeric_conversion_20260916.json")
            if adm["variants"]!=read(converted)["variants"]:
                raise ValueError("Different numeric audit")
        trace = checked(REC/f"results/R003-{ds}","trace.npz","trace")
        cp = frozen(ds)/"out"/WORKING/"high_sensitivity_checkpoint"
        evidence = read(REC/f"results/R003-{ds}/verified.json")
        q,t,_ = checkpoint(cp,evidence["checkpoint"])
        sp,length,width = verify_inputs(ds,folder,read(plan),cp,trace)
        x,y = trace["x"],trace["y"]
        if np.any(x==y) or len(np.unique(x.astype(np.int64)*len(sp)+y))!=len(x):
            raise ValueError("Malformed direction roster")
        hmm = counts(q,t,sp,width)
        num = hmm[x,sp[y]]
        if np.any(num>100) or np.any((trace["found"]>0)&(num==0)):
            raise ValueError("Unexpected HMM output count")
        first = len(q)
        del q,t,hmm
    variants,records = {},[]
    for tag in ("all_hits","top100"):
        with timed(clock,tag):
            pick = read(converted)["variants"][tag]
            if pick["cap"]!=dict(all_hits=None,top100=100)[tag]:
                raise ValueError("Unrecognized cap")
            path = numeric/tag/WORKING/"high_sensitivity_checkpoint"
            q,t,w = checkpoint(path,pick["manifest"]["sha256"],(digest(cp/"gene_names.txt"),sp))
            monotone(q)
            variants[tag] = probe_rank(x,y,q,t,w,sp,length)
            rank,score,ties,total = variants[tag]
            records.append(dict(variant=tag,proteomes=width,genes=len(sp),hmm_all=first,
                 comparator_all=len(q),directed=len(x),reported=int(np.sum(rank>0)),
                 ties=int(np.sum(ties>0)),file=pick["manifest"]["sha256"]))
            del q,t,w
    readback(variants["all_hits"],variants["top100"])
    rank,score,ties,total = variants["all_hits"]
    table(dest/"bindings.tsv",records)
    np.savez_compressed(dest/"probes.npz",x=x,y=y,budget=num,rank=rank,raw=score,ties=ties,total=total)
    write(dest/"verified.json",dict(dataset=ds,clock=clock,job=os.environ["SLURM_JOB_ID"],
              code=digest(__file__),binding=SOURCE[ds],trace=evidence["trace"],
              files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
