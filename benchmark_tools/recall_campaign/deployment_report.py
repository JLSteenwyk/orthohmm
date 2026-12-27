"""Assemble and revalidate R542 (identity) or R615 (timing) without pooling."""
import argparse
from collections import defaultdict
import math

from common import HERE,REC,digest,read
from panel import rows
from report import table
from screen_report import cost

# In R222 alignments and gene_trees are counts, not directory digests.
CORRESPONDENCE = dict(genes="genes",groups="orthogroups",singletons="singletons",
        prior="execution",search_data="search",partition="partition",output="output",
        tree="tree",events="events",evidence="recovery",native="pairs",edges="edges",
        prior_job="job",prior_cpus="cpus")
TASKS = dict(R542=("R540_plan.tsv","release_check.py",("ob","qfo","three","ygob"),
             ("records","stages")),
             R615=("R614_plan.tsv","small_panel.py",("ob4",),("records","stages","pairs","summary")))


def chronological(plan,actual):
    if not plan or [r["run"] for r in plan]!=[r["run"] for r in actual]:
        raise ValueError("Missing, out-of-order or extra launch")
    seen = set()
    end = 0
    for expected,run in zip(plan,actual,strict=True):
        start,wall = float(run["launch_time"]),float(run["wall_s"])
        if (not math.isfinite(start+wall) or wall<=0 or start<end
                or run["job"] in seen or not run["job"].isdigit()):
            raise ValueError("Overlap, repeated job or invalid time")
        seen.add(run["job"])
        end = start+wall
        if (expected["cpus"]!="32" or expected["memory_gib"]!="128" or
               any(run[k]!=v for k,v in expected.items()
               if k in run and k!="receipt") or run["pilot"]!="False"
               or run["recovery"]!=str(expected["arm"]=="candidate")):
            raise ValueError("Unmatched protocol")


def one(label,check=None):
    protocol,source,datasets,files = TASKS[label]
    if check and check not in datasets:
        raise ValueError("Unknown cohort")
    plan = list(rows(HERE/protocol))
    if check:
        plan = [z for z in plan if z["dataset"]==check]
    out = defaultdict(list)
    for ds in ([check] if check else datasets):
        path = REC/f"results/{label}-{ds}"
        ticket = path/"verified.json"
        stamp = read(ticket)
        if (stamp["dataset"]!=ds or stamp["code"]!=digest(HERE/source)
                or stamp["plan"]!=digest(HERE/protocol)
                or (label=="R615" and stamp["prior"]!=digest(HERE/"R179_records.tsv"))):
            raise ValueError("Invalid receipt")
        out["jobs"].append(dict(run=label,dataset=ds,**cost(ticket)))
        execs = {}
        for file in files:
            target = path/(file+".tsv")
            if digest(target)!=stamp["files"][target.name]:
                raise ValueError("Unverified report")
            for z in rows(target):
                if z.get("dataset",ds)!=ds:
                    raise ValueError("Changed dataset")
                if file=="records":
                    folder = REC/"production"/z["run"]
                    manifest = folder/"verified.json"
                    if (digest(manifest)!=z["receipt"] or read(manifest)["job"]!=z["job"] or
                           z["run"] in execs):
                        raise ValueError("Changed launch receipt")
                    execs[z["run"]] = z["job"]
                elif file=="stages" and (z["run"] not in execs or
                                       z.get("job",execs[z["run"]])!=execs[z["run"]]):
                    raise ValueError("Unmatched stage row")
                out[file].append({"dataset":ds,**z})
    chronological(plan,out["records"])
    if set(z["run"] for z in out["records"])!={z["run"] for z in out["stages"]}:
        raise ValueError("Missing stages")
    if label=="R542":
        ref = {r["experiment"]:r for r in rows(HERE/"R222_ledger.tsv")}
        for r in out["records"]:
            source = ref[r["control"]]
            changes = [field for field,name in CORRESPONDENCE.items() if r[field]!=source[name]]
            if changes:
                raise ValueError(("Contradicts R222",r["run"],changes))
    print(label,len(out["records"]),"verified runs,",len(out["stages"]),"stages")
    if not check:
        for key,data in out.items():
            table(HERE/f"{label}_{key}.tsv",data)


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("label",choices=list(TASKS))
    p.add_argument("--check",help="Verify one completed cohort without exporting")
    args = p.parse_args()
    one(args.label,args.check)
