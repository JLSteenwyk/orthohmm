"""Component-only comparison of repeated-hit validation against release01."""
import importlib
import os
from pathlib import Path
import resource
import shutil
import sys
from time import perf_counter, process_time
from types import ModuleType

import numpy as np

from common import HERE, REC, WORKING, digest, read, task_cpus, timed, write
import leader_probe
from overlap_probe import identify
import repeat_census as census
from report import table
from timed_results import fingerprint
from validation_register import records


# A side-by-side import of only these two modules. Do not replace any
# installed files, alter sys.path or dispatch to another CLI.
CANDIDATE = {
    "recovery_evidence": "8e2b00037501781c9230a29d5c5d42c2456f0871ad0f9a815a30528a70cb0434",
    "compact_recovery": "4c380e44330a49dfa97248434f2808a08512c60951ff839ce2ebfb137327b0c1",
}


def modules():
    base = HERE.parents[2]/"orthohmm-application"/"orthohmm"
    root = Path(os.environ.get("OH_REPEAT_SOURCE",base)).resolve()
    control = read(HERE/"R540_frozen.json")
    previous = REC/control["build"]/"orthohmm"
    unit = ModuleType("agreement_proposal")
    unit.__path__ = [str(root)]
    sys.modules[unit.__name__] = unit
    versions = {}
    for arm,prefix,src in (("old","orthohmm",previous),("new",unit.__name__,root)):
        for name in CANDIDATE:
            file = src/(name+".py")
            expected = CANDIDATE[name] if arm=="new" else control["files"][file.name]
            if digest(file)!=expected:
                raise ValueError(("Wrong implementation",file))
            mod = importlib.import_module(prefix+"."+name)
            if Path(mod.__file__)!=file:
                raise ValueError("Ranking import came from another tree")
            if name=="recovery_evidence":
                versions[arm] = mod
    return versions


def compact():
    from small_check import prepare
    for run in ("R179A01-ob4-seq","R179A02-ob4-seq"):
        row, = records("R179_records",run=run)
        root = REC/"production"/run
        receipt = root/"verified.json"
        if (digest(receipt)!=row["receipt"] or fingerprint(root)!=row["search_data"] or
                any(digest(root/k)!=v for k,v in read(receipt)["files"].items()) or
                {f.name:digest(f) for f in (root/"input").iterdir()}!=read(root/"manifest.json")["inputs"]):
            raise ValueError("Unverified compact input")
    # Use the control's pre-recovery partition, not the result after recovery.
    counts = read(root/"metrics.json")["counts"]
    root = REC/"production/R179A01-ob4-seq"
    if digest(root/"out"/WORKING/"orthohmm_edges_clustered.txt")!=(
            "a215ea70668cbe3ce81a90aad64437752b416dc70a6c99f13553f8eb0497ac5f"):
        raise ValueError("Different pre-recovery grouping")
    _,sp,_,hits,added = prepare(root)
    if (len(hits[0])!=counts["significant_hits"] or len(added[0])!=counts["recovery_significant_hits"]
            or not census.original.missing_taxa.engine.is_c_available()):
        raise ValueError("Unexpected compact case")
    ref = leader_probe.leaders(sp,hits,added)
    record = leader_probe.verify(sp,hits,added,ref)
    return sp,hits,added,record


def challenge(versions):
    for width in (3,130):
        sp = np.arange(width,dtype=np.int32)
        sp[2] = 1
        for before,after in ((1.,1.),(1.,1.125),(1.,2.),(1.,3.),(2.,1.),(3.,1.),(3.,2.)):
            first = ([0,0],[1,2],[2.,before])
            second = ([0],[2],[after])
            for arm,lib in versions.items():
                try:
                    h = lib.leaders(sp,first,second)
                except ValueError as exc:
                    if str(exc)!="Inconsistent score for repeated HMM hit":
                        raise
                    status = "stopped"
                else:
                    status = "ranked"
                    if before==after and (h.score.tolist()!=[2.] or h.runner_up.tolist()!=[before]):
                        raise ValueError("Wrong reference")
                if arm=="new" and (status=="stopped")!=(before!=after):
                    raise ValueError("Wrong new decision")
                yield dict(genes=width,implementation=arm,before=before,after=after,outcome=status)


def costs(versions,name,sp,hits,added,ref):
    n = len(hits[0])+len(added[0])
    if any((lib._compact(sp) and n<=2**23)!=(name=="ob4") for lib in versions.values()):
        raise ValueError("Wrong routing")
    # Warm-up has block zero and is excluded from all paired effects.
    proof = identify((sp,*hits,*added))
    for block in range(5):
        order = ("old","new") if block in (0,1,3) else ("new","old")
        for pos,arm in enumerate(order,1):
            print(name,block,arm,flush=True)
            run = versions[arm].leaders
            start,c0 = perf_counter(),process_time()
            h = run(sp,hits,added)
            cpu,wall = process_time()-c0,perf_counter()-start
            peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
            if (len(h.target)!=int(ref["ranked"]) or identify(h)!=ref["digests"] or
                    identify((sp,*hits,*added))!=proof):
                raise ValueError("Ranking or input mismatch")
            del h
            yield dict(sample=name,block=block,position=pos,implementation=arm,genes=len(sp),
                       primary=len(hits[0]),secondary=len(added[0]),ranked=int(ref["ranked"]),
                       wall_s=wall,cpu_s=cpu,cumulative_process_kib=peak,inputs=proof,
                       ranks=ref["digests"])


def run(label):
    if task_cpus()!=1 or shutil.disk_usage(REC).free<200*2**30:
        raise ValueError("Resources")
    dest = REC/"results"/label
    dest.mkdir()
    clock = {}
    with timed(clock,"load"):
        ticket = REC/"results/R945-qfo/verified.json"
        job, = records("R945_jobs")
        if (digest(ticket)!=job["sha256"] or read(ticket)["script"]!=digest(census.__file__)):
            raise ValueError("Different R945")
        versions = modules()
        small = compact()
    with timed(clock,"compact"):
        data = list(costs(versions,"ob4",*small))
        del small
    with timed(clock,"qfo_input"):
        sp,hits,added,ref = census.material()
        if read(ticket)["inputs"]!=identify((sp,*hits,*added)) or read(ticket)["ranks"]!=ref["digests"]:
            raise ValueError("Different QfO sample")
    with timed(clock,"qfo"):
        data.extend(costs(versions,"qfo",sp,hits,added,ref))
        del sp,hits,added
    with timed(clock,"examples"):
        table(dest/"challenge.tsv",list(challenge(versions)))
    table(dest/"runs.tsv",data)
    write(dest/"verified.json",dict(dataset="all",job=os.environ["SLURM_JOB_ID"],clock=clock,
          script=digest(__file__),candidate=CANDIDATE,parent=digest(ticket),
          files={f:digest(dest/f) for f in ("challenge.tsv","runs.tsv")}))


if __name__=="__main__":
    run(sys.argv[1])
