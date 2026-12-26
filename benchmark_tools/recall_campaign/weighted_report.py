"""R233/234. Validate source identity, issued arrays and software checks."""
import numpy as np
from common import REC,HERE,read,digest
from report import table
from screen_report import cost
from sim_cli import identity
from other_reports import collect
from coverage_audit import audit

JOBS=(("r234unit",107525,"unit"),("r234int",107526,"unit_integration"),
      ("r234py",107527,"unit_integration_plus_nojit"))


def tests():
    build="weight01"
    for run,job,_ in JOBS:
        if "Exit status: 0\n" not in (REC/f"logs/{run}-{job}.log").read_text():
            raise ValueError("Incomplete application tests")
    audit(dict(build=build,files=identity(REC/build)),"R234",JOBS)
    collect("R232",["columns"],["micro"])


def compare(dataset,original="R227b",target="R233"):
    paths=[REC/f"results/{run}-{dataset}" for run in (original,target)]
    inputs=[read(root/"verified.json") for root in paths]
    for field in ("source","weight","method","code","cpu","dataset"):
        if inputs[0][field]!=inputs[1][field]:
            raise ValueError(f"Method discrepancy: {field}")
    build=read(paths[1]/"verification_build.json")
    if (digest(paths[1]/"verified.json")!=build["receipt"] or
        build["build_files"]!=identity(REC/build["build"])):
        raise ValueError("Inconsistent profile build")
    for base,test in zip(paths,inputs):
        for name,expected in test["files"].items():
            if digest(base/name)!=expected:
                raise ValueError("Changed profile")
    for name in ("emission.npy","counts.tsv"):
        if inputs[0]["files"][name]!=inputs[1]["files"][name]:
            raise ValueError(f"Nonidentical {name}")
    with np.load(paths[0]/"profiles.npz") as a,np.load(paths[1]/"profiles.npz") as b:
        if sorted(a)!=sorted(b) or any(a[f].dtype!=b[f].dtype or not np.array_equal(a[f],b[f]) for f in a):
            raise ValueError("Profile content changed")
        n=len(a["source"])
        columns=int(a["length"].sum())
    t1,t2=(a["clock"]["profile"] for a in inputs)
    return dict(dataset=dataset,control=original,candidate=target,cpu_budget=inputs[0]["cpu"],
       profiles=n,columns=columns,control_s=t1["wall_s"],candidate_s=t2["wall_s"],
       control_cpu=t1["cpu_s"],candidate_cpu=t2["cpu_s"],ratio=t1["wall_s"]/t2["wall_s"],
       cpu_ratio=t1["cpu_s"]/t2["cpu_s"],identical=True,emission_sha256=inputs[0]["files"]["emission.npy"],
       control_peak_kib=cost(paths[0]/"verified.json")["job_max_process_kib"],
       candidate_peak_kib=cost(paths[1]/"verified.json")["job_max_process_kib"])


if __name__=="__main__":
    tests()
    table(HERE/"R233_checked.tsv",[compare(k) for k in ("ob","three","qfo")])
