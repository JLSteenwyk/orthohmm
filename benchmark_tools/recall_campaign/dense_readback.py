"""R752. Rescore 24 archived commands per seed against independently regenerated truth."""
import os
from pathlib import Path
import subprocess
import sys

from common import HERE, REC, digest, read, task_cpus, write
from endpoint_tables import keyed
from panel import rows
import reader_env
from report import table


def verify(root, name):
    folder = root/name
    receipt = read(folder/"verified.json")
    if receipt["dataset"]!=name.split("-")[1] or any(
            digest(folder/f)!=sha for f,sha in receipt["files"].items()):
        raise ValueError(("Changed files",name))
    return receipt


def rescore(label):
    import dense_pairs as fresh
    tag = label.split("-")[1]
    base = REC/"results"
    root = base/("R751-"+tag)
    data = verify(base,"R751-"+tag)
    if (data["setup"]!=digest(base/"R750-all/verified.json")
            or data["driver"]!=digest(HERE/"dense_generate.py")
            or any(digest(HERE/name)!=sha for name,sha in data["packet"].items())):
        raise ValueError("Different simulator")
    seed = data["seed"]
    before = verify(base,"R706-"+tag)
    for r in ("R704-"+tag,"R705-"+tag):
        if digest(base/r/"verified.json")!=before["parents"][r]:
            raise ValueError("Unmatched raw source")
        verify(base,r)
    stored = keyed(rows(base/("R706-"+tag)/"scores.tsv"),"taxa","mode","arm","scope")
    if len(stored)!=48:
        raise ValueError("Missing score")
    anchor = fresh.reference(root/"raw",seed,48)
    for n in fresh.panel.SIZES:
        full = fresh.reference(root/"raw",seed,n)
        case = f"dense{n}_{seed}"
        for arm in ("control","recovery","of"):
            for mode in ("seq","phy"):
                where = (base/("R705-"+tag)/(case+"-"+mode) if arm=="of" else
                         base/("R704-"+tag)/case/(arm+"_"+mode))
                refs = {s:stored.pop((str(n),mode,arm,s)) for s in ("full","shared48")}
                status, = {r["status"] for r in refs.values()}
                if status!="complete":
                    if arm=="of" or read(where/"status.json")["status"]!=status:
                        raise ValueError("Unverified abstention")
                    results = {s:dict(calls=None,tp=None,fp=None,fn=None,pair_digest=None) for s in refs}
                else:
                    results = fresh.observe(where/"out",arm,mode,full,anchor)
                    for s in refs:
                        fresh.compare(results[s],refs[s])
                for scope,r in results.items():
                    if refs[scope]["seed"]!=str(seed):
                        raise ValueError("Wrong history")
                    yield dict(seed=seed,taxa=n,mode=mode,arm=arm,scope=scope,status=status,
                               **{k:r[k] for k in ("calls","tp","fp","fn","pair_digest")})
        print(case, "matched",flush=True)
    if stored:
        raise ValueError("Unvisited scores")


def run(name):
    dest = REC/"results"/name
    tag = name.split("-")[1]
    if task_cpus()!=1 or tag not in {f"p{i}" for i in range(8)}:
        raise ValueError("One history per worker")
    dest.mkdir()
    exe = dest.parent/"R750-all/venv/bin/python"
    env = reader_env.isolated(dest)
    env["OH_ARCHIVE"] = str(REC.parents[2])
    subprocess.run([str(exe),"-B",str(HERE/"dense_readback.py"),name,"--worker"],
                   env=env,cwd=dest,check=True)
    file = dest/"counts.tsv"
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=tag,script=digest(__file__),
          reader=digest(HERE/"dense_pairs.py"),original=digest(REC/f"results/R706-{tag}/verified.json"),
          regenerated=digest(REC/f"results/R751-{tag}/verified.json"),files={file.name:digest(file)}))


if __name__=="__main__":
    if sys.argv[2:]==["--worker"]:
        if Path.cwd()!=REC/"results"/sys.argv[1] or Path("counts.tsv").exists():
            raise ValueError("Not in fresh output directory")
        table(Path("counts.tsv"),list(rescore(sys.argv[1])))
    else:
        run(sys.argv[1])
