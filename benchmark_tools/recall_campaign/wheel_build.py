"""R657: independent clean CPU-only builds from the exact release commit."""
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

from common import BUILD, HERE, PIN, REC, SPEED, digest, read, task_cpus, write
from report import table


PIN_RELEASE = "3b3f56cbefc1550a429d51b9dc00350baddb325aacd3cf9e0b070dd71e41f181"
TARGETS = ("baseline", "native")
PROBE = """
import json, orthohmm, leidenalg._c_leiden, numba
from orthohmm.search import prefilter, viterbi, msa_center_star
hmm, hmm_ok = viterbi._load_c_hmm()
seeds, seed_ok = prefilter._load_c_prefilter()
if not (hmm_ok and seed_ok):
    raise RuntimeError("Missing optimized CPU search")
print(json.dumps(dict(module=orthohmm.__file__, leiden=leidenalg._c_leiden.__file__,
    avx2=bool(hmm.hmm_have_avx2()), jit=not numba.config.DISABLE_JIT,
    libraries=[x._name for x in (hmm, seeds, msa_center_star._load_pair_align())])))
"""


def release():
    path = HERE/"R540_frozen.json"
    if digest(path) != PIN_RELEASE or read(path)["python"] != sys.version:
        raise ValueError("Release mismatch")
    return read(path)


def runtime():
    pin = SPEED/"head35/panel/freeze.json"
    if digest(pin) != PIN["panel_sha256"]:
        raise ValueError("Runtime mismatch")
    return read(pin)


def inventory(folder):
    return {str(f.relative_to(folder)):digest(f) for f in sorted(folder.rglob("*"))
            if f.suffix in (".py",".so") and f.is_file()}


def check_files(package, expected):
    py = {name:value for name,value in expected.items() if name.endswith(".py")}
    libs = {name for name in expected if name.endswith(".so") and "cuda" not in name}
    files = inventory(package)
    if len(libs) != 3 or not py or set(files) != set(py) | libs or any(files[k]!=v for k,v in py.items()):
        raise ValueError("Incomplete build or changed Python source")
    return files


def environ(root, work, cores, jit):
    # Never expose either the archived or development orthohmm to an installed CLI.
    env = dict(PATH=runtime()["spec"]["path"], PYTHONPATH=str(root), PYTHONHASHSEED="0",
        PYTHONDONTWRITEBYTECODE="1", PYTHONNOUSERSITE="1", OMP_NUM_THREADS=str(cores),
        NUMBA_NUM_THREADS=str(cores), NUMBA_CACHE_DIR=str(work/"cache"),
        NUMBA_DISABLE_JIT="0" if jit else "1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
        CUDA_VISIBLE_DEVICES="", NUMPY_MADVISE_HUGEPAGE="0", TMPDIR=str(work/"tmp"))
    for name in ("tmp", "cache"):
        (work/name).mkdir()
    out = dict(os.environ, **env)
    native = runtime()["identity"]["files"]
    for file in (sys.executable, *(shutil.which(s, path=env["PATH"]) for s in ("FastTree","mafft"))):
        if not file or native.get(file)!=digest(file):
            raise ValueError("Changed tool dependency")
    return out


def probe(root, work, env, target, jit):
    expected = release()
    files = check_files(root/"orthohmm", expected["files"])
    result = json.loads(subprocess.check_output([sys.executable,"-c",PROBE],cwd=work,env=env,text=True))
    leiden = Path(result["leiden"])
    libs = {Path(x).resolve() for x in result["libraries"]}
    if (Path(result["module"]).resolve()!=root/"orthohmm/__init__.py"
            or leiden.resolve().parent != root/"leidenalg" or digest(leiden)!=expected["leiden"]
            or libs!={root/"orthohmm"/k for k in files if k.endswith(".so")}
            or result["jit"] != jit or result["avx2"] != (target=="native")):
        raise ValueError(("Unexpected runtime", result))
    return result, files


def build(dest, repo, target, pin):
    dest.mkdir()
    src, out, root = (dest/n for n in ("src", "wheels", "site"))
    src.mkdir()
    with (dest/"source.tar").open("xb") as f:
        subprocess.run(["git","archive","--format=tar",pin["app"]],cwd=repo,stdout=f,check=True)
    subprocess.run(["tar","xf",str(dest/"source.tar")],cwd=src,check=True)
    files = inventory(src/"orthohmm")
    if files != {f:v for f,v in pin["files"].items() if f.endswith(".py")}:
        raise ValueError("Unexpected archive contents")
    base = [sys.executable, "-m", "pip"]
    options = ["--no-cache-dir", "--no-deps", "--no-index", "--disable-pip-version-check"]
    env = dict(PATH="/usr/bin:/bin", PYTHONNOUSERSITE="1", PYTHONDONTWRITEBYTECODE="1",
               ORTHOHMM_CPU_TARGET=target, CC="/usr/bin/gcc", HOME=str(dest), TMPDIR=str(dest))
    subprocess.run(base+["wheel",*options,"--no-build-isolation","-w",str(out),"."],
                   check=True,cwd=src,env=env)
    wheel, = out.glob("*.whl")
    subprocess.run(base+["install",*options,"--target",str(root),str(wheel)],
                   check=True,cwd=dest,env=env)
    # Pin the same external dependency, without placing BUILD itself on sys.path.
    for d in ("leidenalg", "leidenalg-0.11.0.dist-info"):
        shutil.copytree(BUILD/d,root/d,ignore=shutil.ignore_patterns("__pycache__"))
    result, files = probe(root,dest,environ(root,dest,1,True),target,True)
    write(dest/"probe.json",dict(probe=result,files=files))
    return dict(target=target,commit=pin["app"],archive=digest(dest/"source.tar"),
        wheel=digest(wheel),avx2=result["avx2"],python_files=sum(x.endswith(".py") for x in files),
        probe=digest(dest/"probe.json"),**{Path(k).stem:v for k,v in files.items() if k.endswith(".so")})


def run(name):
    if task_cpus() != 1 or name.split("-")[1]!="all":
        raise ValueError("Wrong allocation or destination")
    repo = HERE.parents[2]/"orthohmm-application"
    dest = REC/"results"/name
    dest.mkdir()
    pin = release()
    builds = [build(dest/t,repo,t,pin) for t in TARGETS]
    if (len({r["archive"] for r in builds})!=1 or len({r["hmm_viterbi"] for r in builds})!=2):
        raise ValueError("Not a paired contrast")
    table(dest/"builds.tsv",builds)
    write(dest/"verified.json",dict(dataset="all", job=os.environ["SLURM_JOB_ID"], pin=PIN_RELEASE,
        gcc=digest("/usr/bin/gcc"), script=digest(__file__), files={"builds.tsv":digest(dest/"builds.tsv")}))


if __name__ == "__main__":
    run(sys.argv[1])
