"""R221. Reproduce the telemetry defect and prove unchanged fixture predictions."""
import os
import random
import subprocess
import sys

from common import HERE,REC,BUILD,PHY,PIN,digest,read,write,timed
from report import table
from sim_cli import identity
from timed_results import fingerprint


def counts(folder):
    genes=0
    groups=0
    single=0
    with (folder/"out/orthohmm_orthogroups.txt").open() as stream:
        for row in stream:
            header,*names=row.split()
            if not names or not header.endswith(":"):
                raise ValueError("Malformed orthogroup")
            groups+=1
            genes+=len(names)
            single+=int(len(names)==1)
    return dict(genes=genes,orthogroups=groups,singletons=single)


def versions():
    old=read(REC/"frozen01.json")
    if digest(REC/"frozen01.json")!=PIN["production_candidate"]["freeze_sha256"]:
        raise ValueError("Wrong control")
    control=identity(REC/"frozen01")
    revised=identity(REC/"report01")
    delta={f for f in set(control)|set(revised) if control.get(f)!=revised.get(f)}
    if (old["files"]!=control or delta-{"search/csrc/hmm_viterbi_cuda.so"}!={"helpers.py"}
            or any(v!=digest(HERE.parents[2]/"orthohmm-application"/"orthohmm"/k)
                   for k,v in revised.items() if k.endswith(".py"))):
        raise ValueError("Unexpected source or CPU library change")
    return control,revised


def one(dest,inputs,build,mode):
    path=dest/f"{build}_{mode}"
    path.mkdir()
    output=path/"out"
    output.mkdir()
    metrics=path/"metrics.json"
    cmd=[sys.executable,"-m","orthohmm",str(inputs),"-o",str(output),"-c","1","--threads_per_worker","1",
         "--metrics_json",str(metrics),*PIN["seq"],"--family_recovery"]
    if mode=="phy":
        cmd.extend(PIN["phy_add"])
    env={**os.environ,"PYTHONPATH":os.pathsep.join([str(REC/build),str(BUILD)]),
         "NUMBA_NUM_THREADS":"1","OMP_NUM_THREADS":"1","CUDA_VISIBLE_DEVICES":""}
    with (path/"native.log").open("x") as log:
        subprocess.run(cmd,env=env,cwd=path,stdout=log,stderr=subprocess.STDOUT,check=True,timeout=300)
    data=read(metrics)
    results=data["counts"].copy()
    n=results.pop("singletons")
    details=counts(path)
    if data["status"]!="complete" or any(results[k]!=details[k] for k in ("genes","orthogroups")):
        raise ValueError("Mismatched membership")
    files={"membership_sha":digest(output/"orthohmm_orthogroups.txt"),"search":fingerprint(path)}
    if mode=="phy":
        for f in sorted((output/PHY).glob("*.tsv")):
            files[f.stem]=digest(f)
        files["tree"]=digest(output/PHY/"species_tree.rooted.nwk")
        if len(files)<8 or "orthohmm_pairwise_orthologs" not in files:
            raise ValueError("Missing gene trees or pair predictions")
    return dict(build=build,mode=mode,**details,reported=n,**files),results


def run(dest):
    app=HERE.parents[2]/"orthohmm-application"
    sys.path.insert(0,str(app))
    from tests.support import fixture
    dest.mkdir()
    inputs=dest/"input"
    inputs.mkdir()
    before,after=versions()
    proteins=fixture()
    proteins["S1"]["S1_isolate"]="".join(random.Random(381).choices("ACDEFGHIKLMNPQRSTVWY",k=200))
    for name,sequences in proteins.items():
        (inputs/(name+".faa")).write_text("".join(f">{k}\n{v}\n" for k,v in sequences.items()))
    clock={}
    values=[]
    for mode in ("seq","phy"):
        for build in ("frozen01","report01"):
            with timed(clock,build+"_"+mode):
                row,result=one(dest,inputs,build,mode)
            print(build,mode,"observed",row["singletons"],"reported",row["reported"],flush=True)
            if build=="frozen01":
                control=row,result
            elif (result!=control[1] or row["singletons"]==0 or row["reported"]!=row["singletons"]
                    or control[0]["reported"]>=row["singletons"]
                    or any(row[k]!=v for k,v in control[0].items() if k not in ("reported","build"))):
                raise ValueError("Prediction changed or reporting not fixed")
            values.append(row)
    table(dest/"verification.tsv",values)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset="fixture",clock=clock,
          source=digest(__file__),fixture=digest(app/"tests/support.py"),control=before["helpers.py"],
          corrected=after["helpers.py"],files={"verification.tsv":digest(dest/"verification.tsv")}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
