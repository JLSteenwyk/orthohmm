"""Bind direct CLI launches to their measured receipts without GNU time."""
from common import HERE, REC, digest, read
from panel import rows
from report import table


def inventory(root, proof, outputs, build, launcher, monitor):
    if (proof["dataset"]!="ob4" or proof["build"]!=build or
            proof["source"]!=launcher or proof["driver"]!=monitor or
            [r["mode"] for r in outputs]!=["seq","phy"] or
            proof["files"]!={"products.tsv":digest(root/"products.tsv")} or
            proof["runs"]!={r["run"]:r["receipt"] for r in outputs}):
        raise ValueError("Guard evidence")
    stop = 0.
    for r in outputs:
        name = "R962-ob4-"+r["mode"]
        folder = root/name
        path = folder/"verified.json"
        ticket = read(path)
        m = read(folder/"manifest.json")
        cost = read(folder/"resources.json")
        if (name!=r["run"] or digest(path)!=r["receipt"] or r["job"]!=proof["job"] or
                any(d["job"]!=r["job"] or d["mode"]!=r["mode"] or d["dataset"]!="ob4"
                    for d in (ticket,m)) or m["runner"]!=monitor or m["freeze_sha"]!=build
                or m["launch_time"]<stop or cost["wall_s"]<=0 or cost["exit"]
                or cost["affinity_violations"] or cost["oom_kills"] or not m["recovery"]
                or m["pilot"] or m["memory_limit"]!=128*2**30 or len(set(m["cpus"]))!=32
                or cost["samples_sha256"]!=r["samples"] or not
                {"manifest.json","resources.json","samples.jsonl","metrics.json","native.log",
                 "validation.json"}<=ticket["files"].keys()
                or any(digest(folder/f)!=sha for f,sha in ticket["files"].items())
                or any(str(cost[k])!=r[k] for k in ("cpu_s","wall_s","task_memory_peak_bytes"))):
            raise ValueError("Invalid monitored CLI: "+name)
        stop = m["launch_time"]+cost["wall_s"]


def guard():
    root = REC/"results/R962-ob4"
    path = root/"verified.json"
    proof = read(path)
    data = list(rows(root/"products.tsv"))
    inventory(root,proof,data,digest(HERE/"R961_frozen.json"),
              digest(HERE/"guard_fresh.py"),digest(HERE/"fresh_cli.py"))
    return dict(run=root.name,job=proof["job"],dataset="ob4",commands=len(data),
                receipt=digest(path),launcher=proof["source"],driver=proof["driver"]),data


def export_guard():
    receipt,data = guard()
    table(HERE/"R962_launch.tsv",[receipt])
    table(HERE/"R962_products.tsv",[dict(dataset="ob4",**r) for r in data])


def small_run(folder,planned,plan):
    path = folder/"direct.json"
    proof = read(path)
    manifest = read(folder/"manifest.json")
    cost = read(folder/"resources.json")
    files = proof["files"]
    if (proof["plan"]!=plan or manifest["job"]!=proof["job"] or folder.name!=planned["run"]
            or manifest["method"]!=planned["method"] or cost["exit"]!=0
            or any(str(proof[k])!=value for k,value in planned.items())
            or not {"manifest.json","resources.json","validation.json","samples.jsonl",
                    "native.log","clocks.json"}<=files.keys()
            or files["samples.jsonl"]!=cost["samples_sha256"]
            or files.keys()!={p.name for p in folder.iterdir() if p.is_file() and p!=path}
            or any(digest(folder/f)!=h for f,h in files.items())):
        raise ValueError(("Invalid small timing",folder.name))
    return dict(run=folder.name,job=proof["job"],exit=0,source=digest(path))


if __name__=="__main__":
    export_guard()
