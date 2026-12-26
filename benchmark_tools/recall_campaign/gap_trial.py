"""R414: bound alignment masking on the R387 roster without changing any family."""
from importlib.metadata import version
import os
import shutil
import sys
import time

import numpy as np
import clipkit.api as api

import likelihood as previous
from common import HERE,REC,digest,read,timed,write
from flow_capacity import ceiling
from panel import rows
from report import table
from reference import Dataset
from scores import Outcome
from screen_combine import cache


def mask_eligibility(original,kept,minimum):
    if not 0<=kept<=original or not 0<=minimum<=kept:
        raise ValueError("Impossible mask")
    if kept==original:
        return "unchanged"
    if kept<20:
        return "short"
    return "use" if minimum>=10 else "low_coverage"


def mask(input_path,dest):
    original = previous.pipeline._read_fasta(input_path)
    start = time.process_time()
    run,_ = api.clipkit(input_file_path=str(input_path),mode="smart-gap",sequence_type="aa",threads=1)
    msa = run.msa
    x = msa.seq_records
    y = msa.trimmed
    if ([record.id for record in run.alignment]!=list(original) or
        x.shape[0]!=len(original) or y.shape[1]!=msa.length or y.shape[0]!=len(original)):
        raise ValueError("Sequence order changed")
    for raw,row in zip(original.values(),x,strict=True):
        if raw!="".join(row):
            raise ValueError("Alignment changed")
    missing = np.isin(x,list("-?Xx*"))
    minimum = int((~np.isin(y,list("-?Xx*"))).sum(axis=1).min())
    keep = mask_eligibility(msa.original_length,msa.length,minimum)
    if keep=="use":
        with dest.open("x") as stream:
            for token,row in zip(original,y,strict=True):
                stream.write(">"+token+"\n"+"".join(row)+"\n")
    return dict(guard=keep,threshold=float(run.gaps),retained=msa.length,minimum=minimum,
                gap_fraction=float(missing.mean()),gappy_rows=int((missing.mean(axis=1)>.5).sum()),
                gappy_columns=int((missing.mean(axis=0)>.5).sum()),cpu_s=time.process_time()-start,
                masked=digest(dest) if keep=="use" else None)


def lock():
    if version("clipkit")!="2.11.4":
        raise ValueError("Different trimmer")
    tool = digest(shutil.which("FastTree"))
    if tool!=read(REC/"results/R349-qfo/verified.json")["builder_sha"]:
        raise ValueError("Different FastTree")
    return dict(version=version("clipkit"),code=digest(__file__),api=digest(api.__file__),fasttree=tool,
                predecessor=previous.policy(),design=digest(previous.PILOT/"design.tsv"))


def coverage(entries,d):
    saved = {tag:read(previous.parent(tag)/"records.json") for tag in previous.PARENTS}
    selected = np.full(d.n,-1,np.int32)
    for j,r in enumerate(entries):
        if r["guard"]=="use":
            genes = saved[r["source"]][int(r["index"])]
            if np.any(selected[genes]>=0):
                raise ValueError("Shared source")
            selected[genes] = j
    prior = cache(d,"R135","phy")
    for ref in d.refs:
        old = Outcome(ref,pairs=prior["keys"])
        subset = (selected[ref.x]>=0)&(selected[ref.x]==selected[ref.y])
        yield dict(endpoint=ref.name,**ceiling(ref,old,subset))


def run(dest):
    dest.mkdir()
    clock = {}
    with timed(clock,"design"):
        before = lock()
        entries = list(previous.assign(list(previous.inventory())))
        registry = list(rows(previous.PILOT/"design.tsv"))
        if len(entries)!=len(registry) or any(any(str(value)!=q[field] for field,value in r.items()
                            if value is not None) for r,q in zip(entries,registry,strict=True)):
            raise ValueError("Different R387 roster")
    results = []
    with timed(clock,"mask"):
        for r in entries:
            if not r["active"]:
                results.append(dict(**r,guard="bypass"))
                continue
            tag,group = r["source"],r["family"]
            source = previous.parent(tag)/"alignments"/(group+".faa")
            record = mask(source,dest/f"{tag}_{group}.faa")
            if digest(source)!=r["alignment"]:
                raise ValueError("Changed source alignment")
            results.append(dict(**r,**record))
            if len(results)%50==0:
                print("evaluated",len(results),flush=True)
        table(dest/"mask.tsv",results)
    with timed(clock,"bounds"):
        opportunity = list(coverage(results,Dataset("qfo")))
        table(dest/"bounds.tsv",opportunity)
        original = sum(r["cells"] for r in results)
        removed = sum(r["size"]*(r["width"]-r["retained"]) for r in results if r["guard"]=="use")
        fraction = removed/original
        proceed = fraction>=.01 and sum(x["max_gain"] for x in opportunity)>=.010
    if before!=lock():
        raise ValueError("Changed engine or input binding")
    write(dest/"verified.json",dict(dataset="qfo",job=os.environ["SLURM_JOB_ID"],clock=clock,
           lock=before,fraction=fraction,proceed=proceed,files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
