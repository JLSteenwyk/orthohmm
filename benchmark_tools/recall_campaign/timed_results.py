"""Check the receipts and report resource measurements for production jobs."""
import argparse
import hashlib
import json
from common import HERE,REC,PIN,WORKING,read,digest
from report import table


def fingerprint(root):
    path=root/"out"/WORKING/"high_sensitivity_checkpoint"
    keys=("hit_queries","hit_targets","hit_scores","gene_to_species")
    files={p:digest(path/(p+".npy")) for p in keys}
    files["names"]=digest(path/"gene_names.txt")
    return hashlib.sha256(json.dumps(files,sort_keys=True).encode("ascii")).hexdigest()


def record(root,*,pilot,freeze):
    rc=root/"verified.json"
    receipt=read(rc)
    required={"resources.json","samples.jsonl","validation.json","manifest.json","metrics.json"}
    if not required.issubset(receipt["files"]) or any(digest(root/p)!=v for p,v in receipt["files"].items()):
        raise ValueError("Invalid timing evidence: "+root.name)
    m=read(root/"manifest.json")
    cost=read(root/"resources.json")
    check=read(root/"validation.json")
    if (m["pilot"]!=pilot or any(m[k]!=receipt[k] for k in ("job","dataset","mode"))
            or len(set(m["cpus"]))!=32 or m["memory_limit"]!=128*1024**3
            or cost["exit"] or cost["affinity_violations"] or cost["oom_kills"]):
        raise ValueError("Unexpected run conditions")
    if not pilot and (not freeze or m["freeze_sha"]!=(freeze if m["recovery"] else PIN["panel_sha256"])):
        raise ValueError("Not confirmed by the specified freeze")
    stages=check["stages_wall_s"]
    data=dict(run=root.name,job=m["job"],dataset=m["dataset"],mode=m["mode"],pilot=pilot,
        recovery=m["recovery"],genes=check["genes"],groups=check["groups"],freeze=m["freeze_sha"])
    for name in ("wall_s","cpu_s","utilization","task_memory_peak_bytes","peak_anon_bytes","peak_rss_bytes",
                 "other_busy_cores","busy_siblings"):
        data[name]=cost[name]
    for name in ("search","profile_expansion","clustering","missing_taxon_search","family_recovery","phylogeny"):
        data[name+"_s"]=stages.get(name,"NA")
    data.update(search_data=fingerprint(root),partition=check["partition"],output=check["output"],
                native=check.get("pairs","NA"),tree=check.get("tree","NA"),receipt=digest(rc))
    return data


def audit(names,pilot,freeze):
    jobs=[record(REC/"production"/name,pilot=pilot,freeze=freeze) for name in names]
    if not jobs or len(set(r["job"] for r in jobs))!=len(jobs):
        raise ValueError("Empty list or repeated jobs")
    for d in {r["dataset"] for r in jobs}:
        if len(set(r["search_data"] for r in jobs if r["dataset"]==d))!=1:
            raise ValueError("Initial search changed")
        for mode in ("seq","phy"):
            for recovery in (False,True):
                matches=[r for r in jobs if (r["dataset"],r["mode"],r["recovery"])==(d,mode,recovery)]
                if len({(r["output"],r["partition"],r["native"],r["tree"]) for r in matches})>1:
                    raise ValueError("Biological outputs disagree")
    return jobs


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("label")
    p.add_argument("names",nargs="+")
    p.add_argument("--pilot",action="store_true")
    p.add_argument("--freeze")
    args=p.parse_args()
    table(HERE/(args.label+"_jobs.tsv"),audit(args.names,args.pilot,args.freeze))
