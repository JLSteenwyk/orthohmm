"""Verify exact tree build and preserve GNU time and coverage for software tests."""
import argparse
import re

from common import HERE,REC,digest,read
from coverage_audit import audit
from report import table
from sim_cli import identity


def resources(log):
    def value(pattern):
        found=re.findall(pattern,log)
        if len(found)!=1:
            raise ValueError("Ambiguous GNU time measurement")
        return found[0]
    elapsed=value(r"Elapsed .*?: ([0-9.:]+)")
    return dict(status=int(value(r"Exit status: (\d+)")),
                job_wall_s=sum(float(t)*60**i for i,t in enumerate(reversed(elapsed.split(":")))),
                job_cpu_s=round(sum(float(value(rf"{k} time \(seconds\): ([0-9.]+)"))
                                for k in ("User","System")),4),
                job_max_process_kib=int(value(r"Maximum resident set size \(kbytes\): (\d+)")))


def verify(run,build,jobs,failed=False):
    receipt=read(REC/(build+".json"))
    actual=identity(REC/build)
    initial=identity(REC/"gather01")
    change={k for k in initial.keys()|actual.keys() if initial.get(k)!=actual.get(k)}
    change.discard("search/csrc/hmm_viterbi_cuda.so")
    if (actual!=receipt["files"] or not change or
            change-{"phylogeny.py","phylogeny_pipeline.py"}):
        raise ValueError("Unexpected build")
    stages=("unit","int","py")
    scopes=("unit","unit_integration","unit_integration_plus_nojit")
    logrows=[]
    cases=[]
    for stage,job,scope in zip(stages,jobs,scopes,strict=True):
        tag=run.lower()+stage
        log=REC/f"logs/{tag}-{job}.log"
        cost=resources(log.read_text())
        if (cost["status"]!=0)!=failed:
            raise ValueError("Unexpected result")
        logrows.append(dict(run=run,dataset=stage,job=job,**cost,sha256=digest(log),
                       build=digest(REC/(build+".json"))))
        cases.append((tag,job,scope))
    if not failed:
        audit(receipt,run,cases)
    table(HERE/f"{run}_jobs.tsv",logrows)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("run")
    p.add_argument("build")
    p.add_argument("jobs",nargs=3,type=int)
    p.add_argument("--failed",action="store_true")
    args=p.parse_args()
    verify(args.run,args.build,args.jobs,args.failed)
