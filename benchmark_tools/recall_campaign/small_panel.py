"""R614/615. Post-hoc 4p overhead contrast; keep separate from R179 throughout."""
from collections import defaultdict
import os
import sys

from common import HERE, REC, SPEED, PIN, digest, read, timed, write
from panel import rows
from report import table
import paired_timing as paired
import release_check as deployment
from timing_statistics import spread, MEASURES

ARMS = ("original","frozen","release")
RELEASE = "3b3f56cbefc1550a429d51b9dc00350baddb325aacd3cf9e0b070dd71e41f181"


def design():
    builds = {"frozen":read(HERE/"R138_frozen.json"),"release":read(HERE/"R540_frozen.json")}
    for i,block in enumerate("ABC"):
        for j in range(3):
            name = ARMS[(i+j)%3]
            ref = builds.get(name)
            run = f"R614{block}{j+1}-ob4-seq"
            yield dict(run=run,dataset="ob4",size=4,mode="seq",block=block,position=j+1,
                    arm="candidate" if ref else "control",version=name,cpus=32,memory_gib=128,
                    receipt=ref["build"]+".json" if ref else "none",
                    freeze=RELEASE if name=="release" else paired.FREEZE if name=="frozen" else PIN["panel_sha256"],
                    app=ref["app"] if ref else PIN["app"],runner=paired.RUNNER)


def validate():
    paired.check_build()
    deployment.verify_package(read(HERE/"R540_frozen.json"))
    plan = list(design())
    if (digest(HERE/"fresh_cli.py")!=paired.RUNNER or
        digest(SPEED/"head35/verify36/transfer.json")!=PIN["transfer_sha256"] or
        digest(paired.PANEL/"freeze.json")!=PIN["panel_sha256"] or
        digest(HERE/"R540_frozen.json")!=RELEASE or
        any(digest(REC/r["receipt"])!=r["freeze"] for r in plan if r["arm"]=="candidate")):
        raise ValueError("Changed executable inventory")
    return plan


def audit_one(r,baseline,leiden,reference):
    path = REC/"production"/r["run"]
    new = r["arm"]=="candidate"
    ref = read(REC/r["receipt"]) if new else None
    entry = paired.record(path,pilot=False,freeze=r["freeze"])
    manifest = read(path/"manifest.json")
    v,m = paired.products(path,read(path/"validation.json"),"seq",new)
    cost = read(path/"resources.json")
    paired.audit_manifest(path,manifest,r,ref,baseline,leiden)
    paired.panel.recheck_resources(path,cost,manifest)
    paired.panel.recheck(path,manifest["method"],manifest["inputs"],v)
    paired.panel.check_timing_settings(path,manifest)
    data = paired.upstream(path,REC/"production"/reference["run"],"seq")
    entry.update(version=r["version"],arm=r["arm"],size=r["size"],block=r["block"],
           position=r["position"],launch_time=manifest["launch_time"],edges=data["orthohmm_edges.txt"],
           scientific_files=v["scientific_files"],events="NA",evidence="NA",gene_trees="NA",
           alignments="NA",prior=reference["receipt"],samples_sha256=cost["samples_sha256"])
    for key in ("genes","groups","search_data","partition","output","scientific_files","edges"):
        if str(entry[key])!=reference[key]:
            raise ValueError("Different 4p result: "+key)
    stage = [dict(run=r["run"],version=r["version"],block=r["block"],**row)
             for row in deployment.verify_stages(m,v)]
    return entry,stage


def compare(data):
    model = {(r["block"],r["version"]):r for r in data}
    if len(model)!=9 or len(data)!=9:
        raise ValueError("Incomplete 4p panel")
    for block in "ABC":
        for test,control in (("release","frozen"),("frozen","original"),("release","original")):
            x,y = model[block,test],model[block,control]
            extra = ("missing_taxon_search_s","family_recovery_s") if control=="frozen" else ()
            for metric in MEASURES[:5]+extra:
                a,b = float(x[metric]),float(y[metric])
                if min(a,b)<=0:
                    raise ValueError("Nonpositive measurement")
                yield dict(block=block,version=test,reference=control,metric=metric,value=a,prior=b,
                    ratio=a/b,other_busy=x["other_busy_cores"],prior_busy=y["other_busy_cores"])


def run(dest,lock):
    plan = validate()
    if (digest(HERE/"R614_plan.tsv")!=lock or
         list(rows(HERE/"R614_plan.tsv"))!=[{k:str(v) for k,v in r.items()} for r in plan]):
        raise ValueError("Different R614 plan")
    dest.mkdir()
    clock,results,stages = {},[],[]
    paired.plan()
    refs = {(v["block"],v["arm"]):v for v in rows(HERE/"R179_records.tsv")
             if v["mode"]=="seq" and v["size"]=="4"}
    baseline = read(paired.PANEL/"freeze.json")
    leiden = read(SPEED/"head35/verify36/transfer.json")["runtimes"]["new"]
    for r in plan:
        with timed(clock,r["run"]):
            origin = refs[r["block"],r["arm"]]
            if digest(REC/"production"/origin["run"]/"verified.json")!=origin["receipt"]:
                raise ValueError("R179 reference changed")
            entry,detail = audit_one(r,baseline,leiden,origin)
            results.append(entry)
            stages.extend(detail)
    paired.consistency(results)
    pairs = list(compare(results))
    ratios = defaultdict(list)
    for r in pairs:
        ratios[r["version"],r["reference"],r["metric"]].append(r["ratio"])
    table(dest/"records.tsv",results)
    table(dest/"stages.tsv",stages)
    table(dest/"pairs.tsv",pairs)
    table(dest/"summary.tsv",[dict(version=a,reference=b,metric=k,**spread(v))
                             for (a,b,k),v in ratios.items()])
    write(dest/"verified.json",dict(dataset="ob4",job=os.environ["SLURM_JOB_ID"],clock=clock,
           plan=lock,code=digest(__file__),prior=digest(HERE/"R179_records.tsv"),
           files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    if sys.argv[1:] == ["plan"]:
        planned = validate()
        if any((REC/"production"/r["run"]).exists() for r in planned):
            raise ValueError("Existing folder")
        table(HERE/"R614_plan.tsv",planned)
        print(digest(HERE/"R614_plan.tsv"))
    else:
        run(REC/"results"/sys.argv[1],sys.argv[2])
