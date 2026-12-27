"""R934. Build and freeze two-track choices from the primary HMM hits and Seq output."""
from types import SimpleNamespace
import os
import shutil
import sys

import numpy as np

from common import HERE, REC, WORKING, digest, frozen, read, write, task_cpus, timed
from endpoint_audit import parse
from family_exchange import fingerprint
import path_quartets as graph
import path_trial
import phase_tracks as model
from report import table
from scores import group_stats
from second_opportunities import artifact
from validation_register import records


def inputs(ds):
    # Only the common primary-search checkpoint and the two HMM score tables.
    trace = artifact("R003",ds,"trace.npz")
    work = frozen(ds)/"out"/WORKING/"high_sensitivity_checkpoint"
    genes = work/"gene_names.txt"
    ids = {k:i for i,k in enumerate(genes.read_text().splitlines())}
    sp = np.load(work/"gene_to_species.npy")
    if len(sp)!=len(ids) or max(ids.values())>=len(ids):
        raise ValueError("Sequence dictionary")
    d = SimpleNamespace(checkpoint=work,ids=ids,n=len(ids),name=ds,sp=sp)
    base, = records("R222_ledger",dataset=ds,mode="seq")
    group,_,proof = parse(d,"seq",base)
    source, = records("R053_jobs",dataset=ds)
    replica, = records("R832_jobs",dataset=ds)
    hits = dict(primary=read(trace.parent/"verified.json")["checkpoint"],
                secondary=source["sha256"],repeat=replica["sha256"])
    return d,group,hits,dict(**proof,genes=digest(genes),taxonomy=fingerprint(sp))


def run(label):
    _,ds = label.split("-")
    if (task_cpus()!=1 or shutil.disk_usage(REC).free<200*2**30 or digest(HERE/"COPY_PHASE.md")!=model.LOCK):
        raise ValueError("Protocol or budget")
    dest = REC/"results"/label
    dest.mkdir()
    clock = {}
    with timed(clock,"inputs"):
        d,g,hits,proof = inputs(ds)
        evidence = path_trial.search(d,hits)
        prior = group_stats(g,d.sp)
    with timed(clock,"leaders"):
        top,inventory = graph.neighbors(d.sp,evidence)
        links = model.contacts(top,inventory["reciprocal"])
        leader = fingerprint(top)
        del top,evidence
    with timed(clock,"contexts"):
        plan,summary = model.describe(g,d.sp,links)
    audit = []
    with timed(clock,"matching"):
        chosen = dict(reciprocal=links,**plan)
        for rule,take in model.picks(d.n,plan["context"],plan["decisions"]):
            merged = model.apply(g,plan,take)
            final = group_stats(merged,d.sp)
            selected = plan["context"][take]
            splits = int((selected//d.n==selected%d.n).sum())
            if final["groups"]!=prior["groups"]+splits:
                raise ValueError("Unexpected number of groups")
            chosen[rule]=take
            audit.append(dict(rule=rule,exchanges=len(take)-splits,splits=splits,
                              cross_contacts=int(plan["decisions"][take,1].sum()),
                              choices=fingerprint(take),members=fingerprint(merged),**final,
                              **{"old_"+k:v for k,v in prior.items()}))
    with timed(clock,"store"):
        np.savez_compressed(dest/"tracks.npz",**chosen)
        if (dest/"tracks.npz").stat().st_size>512*2**20:
            raise ValueError("Storage limit")
        table(dest/"counts.tsv",[dict(**inventory,**summary,leader_hash=leader,contacts=fingerprint(links))])
        table(dest/"audit.tsv",audit)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=ds,sources=proof,hits=hits,
          clock=clock,code=digest(__file__),model=digest(model.__file__),graph=digest(graph.__file__),
          reader=digest(path_trial.__file__),lock=model.LOCK,files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1])
