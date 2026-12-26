"""R313. Transfer the R312-eligible sequence rules intact to the full development panel."""
import os
import sys
import time
import numpy as np
from numba import set_num_threads
from profile_trial import bank,verify

import terminal_evidence as trial
import terminal_decisions as rules
import terminal_screen as screen
from common import HERE,REC,WORKING,digest,read,write,task_cpus,timed
from family_space import compact
from panel import rows
from reference import Dataset,contains
from report import table
from scores import Outcome,group_stats,fragmentation
from screen_combine import cache
from screen_islands import controls
from teacher_data import Input,Leaders
from official_recall import closure


def eligible():
    first = REC/"results/R311-dev/verified.json"
    folder = REC/"results/R312-dev"
    stamp = read(folder/"verified.json")
    if (stamp["driver"]!=digest(screen.__file__) or stamp["method"]!=digest(rules.__file__) or
            stamp["parent"]!=digest(first) or read(first)["method"]!=digest(trial.model.__file__) or
            read(first)["driver"]!=digest(trial.__file__) or
            digest(folder/"screen.tsv")!=stamp["files"]["screen.tsv"]):
        raise ValueError("Changed R311 or R312")
    passed = [r for r in rows(folder/"screen.tsv") if r["advance"]=="True"]
    labels = {r["experiment"] for r in passed}
    if len(labels)!=len(passed) or len(labels)!=50 or {r["mode"] for r in passed}!={"seq"}:
        raise ValueError("Changed decision")
    return labels


def profiles(g,sp,db,cpu):
    src,clusters,_ = bank.select(g,sp)
    lib = bank.pe.build_cluster_profiles(clusters,db.ids,db,"BLOSUM62",cpu,
          min_cluster_size=2,gene_to_species=sp,min_species_count=2,sequence_weighting=bank.WEIGHT)
    ids,packed = bank.pe._pack_profiles(lib)
    length,offset,emissions,consensus,insert,trans = packed
    if not np.all(insert==-1) or len(ids)!=len(set(ids)):
        raise ValueError("Unexpected profile")
    return dict(offset=offset,length=length,source=src[ids],seq=consensus,transition=trans),emissions


def scores(d,g,prior,h,lengths,z,passed):
    old = controls(d)[-1]["seq"]
    current = [Outcome(r,groups=g) for r in d.refs]
    if group_stats(g,d.sp)["cross_pairs"]!=len(prior):
        raise ValueError("Not the native closure")
    if np.any(g[prior//d.n]!=g[prior%d.n]) or np.any(np.diff(prior)<=0):
        raise ValueError("Changed sequence pairs")
    start = time.monotonic(),time.process_time()
    remain = set(passed)
    for label,u,v in rules.proposals(g,d.sp,lengths,h,"seq",z):
        if label not in passed:
            continue
        remain.remove(label)
        new,extra = rules.apply(g,d.sp,prior,u,v)
        elapsed = dict(wall_s=time.monotonic()-start[0],cpu_s=time.process_time()-start[1])
        stats = group_stats(new,d.sp)
        if (stats["cross_pairs"]!=len(prior)+len(extra) or len(np.unique(extra))!=len(extra)
                or np.any(contains(prior,extra))):
            raise ValueError("Did not preserve closure")
        for r,b,base in zip(d.refs,old,current,strict=True):
            result = Outcome(r,groups=new)
            delta = result.change(base)
            if delta["lost_tp"] or delta["removed_fp"]:
                raise ValueError("Source disrupted")
            yield dict(experiment=label,mode="seq",endpoint=r.name,**result.summary,
                  **result.change(b),**{"vs_selected_"+k:v for k,v in delta.items()},
                  joins=len(u),extra_pairs=len(extra),**stats,**fragmentation(r,new),
                  native=stats["cross_pairs"],**elapsed)
        start = time.monotonic(),time.process_time()
    if remain:
        raise ValueError("Unscored candidates")


def run(dataset,dest):
    passed = eligible()
    bank.worker_check = verify
    bank.check_spawn()
    build = verify()
    cpu = task_cpus()
    set_num_threads(cpu)
    dest.mkdir()
    clock = {}
    with timed(clock,"input"):
        d = Input(dataset)
        cp,db,sp,_ = bank.prepare(dataset)
        if (digest(cp/"gene_names.txt")!=digest(d.out/WORKING/"high_sensitivity_checkpoint/gene_names.txt")
                or not np.array_equal(sp,d.sp)):
            raise ValueError("Different gene order")
        current = cache(d,"R135","seq")
        g = compact(current["groups"])
        evidence = cache(d,"R201","prior")
        h = Leaders(*(evidence[k] for k in ("offset","target","score","runner")))
    with timed(clock,"weighted"):
        lib = profiles(g,sp,db,cpu)
    z,counts = trial.one(db,g,sp,h,cpu,clock,bank=lib)
    del lib
    with timed(clock,"record"):
        np.savez_compressed(dest/"traced.npz",**z)
        table(dest/"counts.tsv",[counts])
    with timed(clock,"score"):
        if len(current["keys"]):
            raise ValueError("Unexpected native sequence pairs")
        pairs = closure(g,sp,group_stats(g,sp)["cross_pairs"])
        table(dest/"scores.tsv",list(scores(Dataset(dataset),g,pairs,h,db.lengths,z,passed)))
    if verify()!=build or passed!=eligible():
        raise ValueError("Unfrozen experiment")
    write(dest/"verified.json",dict(dataset=dataset,job=os.environ["SLURM_JOB_ID"],clock=clock,
          driver=digest(__file__),rules=digest(rules.__file__),method=digest(trial.model.__file__),
          screen=digest(HERE/"R312_screen.tsv"),build=build,cpu=cpu,
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
