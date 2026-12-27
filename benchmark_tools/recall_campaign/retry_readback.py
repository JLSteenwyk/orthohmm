"""R767. Establish the exact boundary of the two R541C failures; no prediction."""
import os
import sys

from common import HERE,REC,WORKING,digest,read,timed,write
import recovery_replay as prior
from report import table
from timed_results import fingerprint


ROOT = REC/"production/failed_110010_R541C-qfo-seq"
PATH = ROOT/"out"/WORKING
CHECK = PATH/prior.CHECK.name
ERROR = "ValueError: Inconsistent score for repeated HMM hit"


def check():
    result = prior.initial()
    receipt = REC/"results/R708-qfo/verified.json"
    if result!=read(receipt)["result"]:
        raise ValueError("Changed initial failure")
    case,cost,data = [read(ROOT/(k+".json")) for k in ("manifest","resources","metrics")]
    old = read(prior.ORIGINAL/"manifest.json")
    if (case["job"]!="110010" or cost["exit"]!=1 or cost["oom_kills"] or
            cost["affinity_violations"] or data["error"]!=ERROR or data["status"]!="failed"
            or ERROR not in (ROOT/"native.log").read_text()
            or any(case[k]!=old[k] for k in ("inputs","freeze_sha","code","runner"))
            or {p.name:digest(p) for p in (ROOT/"input").iterdir()}!=case["inputs"]
            or digest(ROOT/"samples.jsonl")!=cost["samples_sha256"]):
        raise ValueError("Unexpected retry status")
    if (fingerprint(ROOT)!=result["search"] or
            digest(CHECK/"manifest.json")!=digest(prior.CHECK/"manifest.json") or
            digest(PATH/prior.PART)!=result["refined"] or
            digest(PATH/"orthohmm_edges.txt")!=result["network"]):
        raise ValueError("Different checkpoint")
    reference = read(prior.PRIOR/"metrics.json")
    counts = data["counts"]
    recovery = {k:v for k,v in counts.items() if k.startswith("recovery_")}
    if (len(recovery)!=3 or any(reference["counts"][k]!=v for k,v in counts.items())
            or not data["metadata"]["family_recovery"]):
        raise ValueError("Different stage counts")
    return dict(failed_job=case["job"],status=cost["exit"],error=ERROR,
                wall_s=cost["wall_s"],cpu_s=cost["cpu_s"],peak_rss_bytes=cost["peak_rss_bytes"],
                oom_kills=cost["oom_kills"],affinity_violations=cost["affinity_violations"],
                **{k:result[k] for k in ("genes","hits","edges","groups","search","network","refined")},
                **recovery,source=digest(receipt),log=digest(ROOT/"native.log"),
                metrics=digest(ROOT/"metrics.json"),manifest=digest(ROOT/"manifest.json"),
                cost=digest(ROOT/"resources.json"),samples=cost["samples_sha256"])


def run(name):
    dest = REC/"results"/name
    dest.mkdir()
    clock = {}
    with timed(clock,"check"):
        result = check()
    table(dest/"checks.tsv",[result])
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset="qfo",
          script=digest(__file__),clock=clock,result=result,files={"checks.tsv":digest(dest/"checks.tsv")}))


if __name__=="__main__":
    run(sys.argv[1])
