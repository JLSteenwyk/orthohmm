"""R1010. Verify direct timing receipts from disk without selecting on predictions."""
import hashlib
from math import isfinite
import os
import shutil
import sys

from common import HERE, PHY, REC, WORKING, digest, read, task_cpus, write
import direct_window as d
from panel import rows
from report import table
from screen_report import cost
from timed_results import fingerprint


STAMP = "7267a6460858b19068a9e208a3c9d16889f4d5de13e29a536a92936f9575d1c4"
RESOURCE = ("wall_s","cpu_s","utilization","task_memory_peak_bytes","peak_anon_bytes",
            "peak_rss_bytes","other_busy_cores","busy_siblings","samples_sha256")
FILES = {"manifest.json","resources.json","clocks.json","samples.jsonl",
         "native.log","validation.json"}


def required(r):
    return FILES|({"metrics.json","verified.json"} if r["method"].startswith("new-") else set())


def ticket(folder,r):
    path = folder/"direct.json"
    observed = read(path)
    if (observed["plan"]!=STAMP or any(observed[k]!=v for k,v in r.items()) or
            observed["free"]<(200 if r["run"]=="R1009-a1" else 190)*2**30 or
            not required(r)<=observed["files"].keys() or
            {p.name for p in folder.iterdir() if p.is_file() and p!=path}!=observed["files"].keys() or
            any(digest(folder/k)!=v for k,v in observed["files"].items())):
        raise ValueError("Invalid direct CLI: "+r["run"])
    return observed,digest(path)


def group_hash(folder,extension):
    files = sorted(folder.glob(extension))
    if not files:
        raise ValueError("Empty intermediate inventory")
    h = hashlib.sha256()
    for f in files:
        h.update(f.name.encode()+b"\0"+bytes.fromhex(digest(f)))
    return h.hexdigest()


def science(folder,r,values):
    result = {k:values.get(k) for k in ("genes","groups","partition","output","pairs","tree",
             "mcl","pair_set","rooted_topology","distinct_pairs","events","scientific_files")}
    if r["method"].startswith("new-"):
        root = folder/"out"
        result.update(search_data=fingerprint(folder),edges=digest(root/WORKING/"orthohmm_edges.txt"))
        if r["method"]=="new-phy":
            result.update(evidence=values["recovery_sha256"],
                          candidates=digest(root/WORKING/"phylogeny_candidate_superfamilies.txt"),
                          gene_trees=group_hash(root/PHY/"gene_trees","*.raw.nwk"),
                          alignments=group_hash(root/PHY/"alignments","*.faa"))
    return result


def normalize(folder,m):
    def relative(s):
        return s.replace(str(folder),"<run>")
    return d.checksum(dict(command=[relative(t) for t in m["command"]],
                       environment={k:relative(v) for k,v in m["environment"].items()},
                       tools=m["tools"],host=m["host"],code=m["code"]))


def review(folder,r,base):
    m,resource,evidence = d.eligibility(folder,r,base)
    method = r["method"]
    main = evidence
    if method.startswith("new-"):
        d.paired.record(folder,pilot=False,freeze=d.paired.FREEZE)
        main,_ = d.paired.products(folder,evidence,method[4:],True)
    d.paired.panel.recheck(folder,method,m["inputs"],main)
    style = "stages_elapsed_s" if method.startswith("of-") else "stages_wall_s"
    stages = [dict(run=r["run"],job=m["job"],definition=style,stage=k,seconds=v)
              for k,v in main[style].items()]
    data = dict(**r,job=m["job"],settings=normalize(folder,m),launch=m["launch_time"],
                logical_cpus=",".join(map(str,sorted(m["cpus"]))),
                siblings=",".join(map(str,sorted(m["sibling_cpus"]))),
                **{k:resource[k] for k in RESOURCE})
    result = dict(run=r["run"],job=m["job"],**science(folder,r,evidence))
    return data,result,stages


def verified_after(prior,commands,record,proof):
    if (proof["job"]!=record["job"] or proof["files"]["samples.jsonl"]!=record["samples_sha256"] or
            not isfinite(record["launch"]) or record["launch"]<prior or
            not isfinite(record["wall_s"]) or record["wall_s"]<=0 or
            commands.setdefault(record["method"],record["settings"])!=record["settings"]):
        raise ValueError("Window, Slurm ID or settings")
    return record["launch"]+record["wall_s"]


def run(label):
    if label!="R1010-ob4" or task_cpus()!=1 or shutil.disk_usage(REC).free<190*2**30:
        raise ValueError("Plan or resources")
    base = d.builds()
    plan = d.schedule(STAMP,base)
    out = REC/"results"/label
    out.mkdir()
    records,products,stages = [],[],[]
    settings = {}
    prior = 0.
    for r in plan:
        folder = d.ROOT/r["run"]
        proof,sha = ticket(folder,r)
        entry,product,events = review(folder,r,base)
        prior = verified_after(prior,settings,entry,proof)
        entry.update(receipt=sha,free=proof["free"],plan=proof["plan"],
                     manifest=proof["files"]["manifest.json"],resources=proof["files"]["resources.json"],
                     validation=proof["files"]["validation.json"],native_log=proof["files"]["native.log"])
        records.append(entry)
        products.append(product)
        stages.extend(events)
        print("verified",r["run"],entry["job"],flush=True)
    if len({r["job"] for r in records})!=16 or len(settings)!=4:
        raise ValueError("Missing allocation")
    tables = {"records.tsv":records,"scientific.tsv":products,"stages.tsv":stages}
    for name,data in tables.items():
        table(out/name,data)
    write(out/"verified.json",dict(dataset="ob4",job=os.environ["SLURM_JOB_ID"],source=digest(__file__),
          launcher=digest(d.__file__),plan=STAMP,files={p:digest(out/p) for p in tables}))


def export():
    path = REC/"results/R1010-ob4/verified.json"
    ticket = read(path)
    if (ticket["source"]!=digest(__file__) or ticket["plan"]!=STAMP or
            ticket["launcher"]!=digest(d.__file__) or ticket["dataset"]!="ob4"):
        raise ValueError("Wrong review")
    data = [dict(run="R1010",dataset="ob4",**cost(path))]
    for name,report in (("records","R1009_records"),("scientific","R1010_scientific"),
                        ("stages","R1009_stages")):
        source = path.parent/(name+".tsv")
        if digest(source)!=ticket["files"][source.name]:
            raise ValueError("Review table")
        table(HERE/(report+".tsv"),list(rows(source)))
    table(HERE/"R1010_jobs.tsv",data)


if __name__=="__main__":
    run(sys.argv[1])
