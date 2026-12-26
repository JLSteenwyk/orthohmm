"""Generate only the specified validation or post-freeze confirmation draws via pinned Zombi."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

HERE=Path(__file__).resolve().parent
WORK=Path(os.environ.get("OH_ARCHIVE",HERE.parents[2]/"orthohmm"))/"benchmarks/work"
REC=WORK/"recall_20261225"
PIN=json.loads((HERE/"BEST_CONFIG.json").read_text())
sys.path.insert(0,str(HERE.parents[1]))
from benchmark_tools import prepare_simulation_panel as generate


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read(path):
    return json.loads(Path(path).read_text())


def materialize(stage,folder,freeze):
    first,last=PIN[stage+"_seeds"]
    seeds=tuple(range(first,first+10))
    provenance=dict(stage=stage,executed=[first,last],source=digest(__file__),
                    settings=digest(HERE/"BEST_CONFIG.json"),freeze=None)
    if stage not in ("validation","recheck"):
        if not freeze or read(freeze)["status"]!="frozen" or not read(freeze)["files"]:
            raise ValueError("No frozen inference build; do not access confirmation")
        provenance["freeze"]=digest(freeze)
    original=generate.parameter_sets
    def sixteen(*args,**kwargs):
        params=original(*args,**kwargs)
        params["T"]["TOTAL_LINEAGES"]="16"
        return params
    try:
        if stage=="additional_large":
            generate.parameter_sets=sixteen
        data=generate._materialize(WORK/"Zombi_publication_candidate",folder,
                                    "variable_length_v2",seeds,provenance)
    finally:
        generate.parameter_sets=original
    if len(data["simulation_runs"])!=40 or len(data["datasets"])!=70:
        raise ValueError("Malformed panel")
    return digest(folder/"manifest.json")


def selected(stage,row):
    first,last=PIN[stage+"_seeds"]
    return (first<=row["seed"]<=last and
            (stage!="additional_large" or row["condition"] in ("baseline","turnover")))


def generate_one(folder,manifest,sha,label):
    output=folder/"evidence"/label
    status=output/"status.json"
    if not status.exists():
        subprocess.run([sys.executable,str(HERE.parent/"run_simulation_generation.py"),
            "--manifest",str(manifest),"--manifest-sha256",sha,"--panel",str(folder),
            "--evidence",str(output),"--run",label],check=True)
    evidence=read(status)
    if (evidence["status"]!="complete" or not evidence["output_inventory_recorded"]
            or evidence["provenance"]["manifest"]["sha256"]!=sha):
        raise ValueError("Incomplete panel run: "+label)
    for item in evidence["outputs"]:
        if digest(folder/item["path"])!=item["sha256"]:
            raise ValueError("Unverified simulation output")
    print("complete",label,flush=True)
    return digest(status)


def stage_inputs(folder,stage,sha):
    manifest=folder/"manifest.json"
    data=read(manifest)
    if (digest(manifest)!=sha or data["confirmation"]["stage"]!=stage
            or data["confirmation"]["source"]!=digest(__file__)):
        raise ValueError("Changed panel")
    labels=[row["label"] for row in data["simulation_runs"] if selected(stage,row)]
    rows=[row for row in data["datasets"] if selected(stage,row)]
    counts={"validation":(20,35),"recheck":(20,35),"final":(40,70),"additional_large":(10,10)}
    if (len(set(labels)),len(rows))!=counts[stage]:
        raise ValueError("Unexpected seed schedule")
    workers=int(os.environ["SLURM_CPUS_PER_TASK"])
    if not 1<=workers<=len(os.sched_getaffinity(0)):
        raise ValueError("Incorrect allocation")
    with ThreadPoolExecutor(max_workers=workers) as pool:
        checks=dict(zip(labels,pool.map(lambda label:generate_one(folder,manifest,sha,label),labels)))
    history={}
    for comparison in data["history_equivalence_checks"]:
        a,b=comparison["first"],comparison["second"]
        if a not in checks or b not in checks:
            continue
        def parts(label):
            root=folder/"native"/label
            return {str(p.relative_to(root)):digest(p) for stage in ("T","G")
                    for p in sorted((root/stage).rglob("*")) if p.is_file() and
                    p.name not in set(generate.DEFAULTS.values()) and "Parameters" not in p.parts}
        pa,pb=parts(a),parts(b)
        if not pa or pa!=pb:
            raise ValueError("Divergence controls do not share history: "+a+" "+b)
        history[a]=dict(same=b,n=len(pa))
    for row in rows:
        row["truth_sha256"]=digest(row["truth"])
        if row["parent"] not in checks:
            raise ValueError("Missing seed evidence")
    record=dict(stage=stage,datasets=rows,manifest=sha,generation=checks,history=history,
                runner=digest(__file__),job=os.environ["SLURM_JOB_ID"])
    with (folder/"verified.json").open("x") as f:
        json.dump(record,f,indent=2,sort_keys=True)
    print("verified",len(rows),digest(folder/"verified.json"))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("stage",choices=("validation","recheck","final","additional_large"))
    p.add_argument("--freeze",type=Path)
    p.add_argument("--continue-sha")
    args=p.parse_args()
    root=REC/"simulation"/args.stage
    sha=args.continue_sha or materialize(args.stage,root,args.freeze)
    print("manifest",sha,flush=True)
    stage_inputs(root,args.stage,sha)
