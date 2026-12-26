"""R374. Resource accounting by parent, using the measured assembly runs only."""
from collections import defaultdict
from heapq import heapify,heapreplace
import os
import sys

import numpy as np

import context_transfer as recovery
from common import HERE,REC,digest,read,timed,write
from panel import rows
from report import table
from screen_combine import cache

WORKERS = {"ob":4,"three":5,"qfo":10}  # sacct ReqCPUS on R349


def schedule(values,cores):
    """Fixed-duration greedy packing, not a benchmark of an alternate host."""
    if not len(values) or not np.all(np.isfinite(values)) or np.min(values)<0 or cores<1:
        raise ValueError("Invalid tasks")
    h = [0.]*cores
    heapify(h)
    for v in sorted(values,reverse=True):
        heapreplace(h,h[0]+v)
    return max(h)


def occupancy(times,calls):
    times,calls = np.asarray(times),np.asarray(calls)
    if (len(calls)!=len(times) or min(calls)<0 or not np.all(np.isfinite(times)) or
        np.min(times)<0 or times.sum()<=0):
        raise ValueError("Wrong counts")
    p = np.argsort(-times,kind="stable")[:int(np.ceil(len(times)*.10))]
    return dict(parents=len(times),total_s=times.sum(),longest_s=times.max(),
            p50_s=np.quantile(times,.5),p95_s=np.quantile(times,.95),slowest_decile_s=times[p].sum(),
            inactive=int(np.sum(calls==0)),inactive_s=times[calls==0].sum(),extra=int(calls.sum()),
            slowest_decile_calls=int(calls[p].sum()))


def sizes(elements):
    order = np.array([25,50,100,250,500,1000])
    if elements.min()<2 or elements.max()>order[-1]:
        raise ValueError("Inappropriate size")
    return order[np.searchsorted(order,elements)]


def measure(name):
    src = REC/f"results/R349-{name}"
    receipt = read(src/"verified.json")
    assembly = receipt["clock"]["prepare_and_reconcile"]
    receipt_row, = (r for r in rows(HERE/"R349_jobs.tsv") if r["dataset"]==name)
    if (receipt_row["sha256"]!=digest(src/"verified.json") or
        receipt["files"]["calls.npz"]!=digest(src/"calls.npz") or
        digest(recovery.original.__file__)!=receipt["script"]):
        raise ValueError("Input changed")
    d = recovery.tree.inputs(name)
    old = cache(d,"R135","phy")
    a = cache(d,"R349","calls")
    times = a["times"]
    _,extra,joins = recovery.infer(old["groups"],old["keys"],d.can,a)
    prior, = (r for r in rows(HERE/"R366_identity.tsv") if r["dataset"]==name)
    index = a["family"][extra//d.n]
    n = len(times)
    durations = times[:,2]
    if (len(extra)!=int(prior["additions"]) or joins!=int(prior["joins"]) or np.any(index<0)
        or not np.array_equal(index,a["family"][extra%d.n]) or not np.array_equal(times[:,0],np.arange(n))
        or np.any(times[:,4]) or n!=receipt["stats"]["n_families"]
        or abs(durations.sum()-receipt["stats"]["summed_family_s"])>1e-6
        or not np.array_equal(np.bincount(a["family"][a["family"]>=0]),times[:,1])):
        raise ValueError("Incomplete record")
    adds = np.bincount(index,minlength=n)
    old_resource, = (r for r in rows(HERE/"R222_resources.tsv") if r["dataset"]==name and r["mode"]=="phy")
    eligible, = (r for r in rows(HERE/"R222_stages.tsv") if r["dataset"]==name and
               r["mode"]=="phy" and r["stage"]=="phylogeny")
    cpus = WORKERS[name]
    times = occupancy(durations,adds)
    scale = dict(panel=name,cores=cpus,genes=d.n,participants=receipt["stats"]["genes"],
        measured_s=assembly["wall_s"],measured_cpu_s=assembly["cpu_s"],
        max_process_kib=assembly["max_process_kib"],**times,
        work_share=times["total_s"]/(cpus*assembly["wall_s"]),nominal_lpt_s=schedule(durations,cpus),
        nominal_floor32_s=max(durations.max(),durations.sum()/32),nominal_lpt32_s=schedule(durations,32),
        prior_job=old_resource["job"],prior_cores=old_resource["cpus"],
        prior_phy_cpu_s=eligible["cpu_s"],prior_full_cpu_s=old_resource["cli_cpu_s"],
        extra_cpu_relative=assembly["cpu_s"]/float(old_resource["cli_cpu_s"]))
    bins = sizes(a["times"][:,1])
    parts = []
    for k in np.unique(bins):
        take = bins==k
        parts.append(dict(panel=name,up_to=int(k),**occupancy(durations[take],adds[take])))
    return scale,parts


def run(dest):
    dest.mkdir()
    signature = recovery.lock()
    full,parts,clock = [],[],{}
    for name in WORKERS:
        with timed(clock,name):
            row,info = measure(name)
            full.append(row)
            parts.extend(info)
    table(dest/"costs.tsv",full)
    table(dest/"bins.tsv",parts)
    write(dest/"verified.json",dict(dataset="development",source=digest(__file__),
        job=os.environ["SLURM_JOB_ID"],lock=signature,clock=clock,files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
