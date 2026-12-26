"""Bind an isolated application build to its source, native libraries, and research scripts."""
import argparse
import os
from pathlib import Path
import subprocess
import sys
from common import HERE,BUILD,REC,digest,verify,write
from sim_cli import identity


def git(repo,*args):
    return subprocess.check_output(["git","-C",str(repo),*args],text=True).strip()


def freeze(build,receipt,*,status):
    verify()
    app=HERE.parents[2]/"orthohmm-application"
    release=status=="frozen"
    if release and (git(app,"status","--porcelain") or git(HERE,"status","--porcelain")):
        raise ValueError("Cannot freeze dirty code")
    sources={}
    for path in git(app,"ls-files","--","orthohmm","setup.py").splitlines():
        if path.endswith((".c",".py",".h",".cu",".cpp")):
            sources[path]=digest(app/path)
    files=identity(build)
    dirty=git(app,"status","--porcelain")!=""
    for name,sha in files.items():
        if name.endswith(".py") and (digest(app/"orthohmm"/name)!=sha or
                   (release and sources.get("orthohmm/"+name)!=sha)):
            raise ValueError("Build differs from source: "+name)
    if release:
        for name,sha in sources.items():
            if name.startswith("orthohmm/") and name.endswith(".py") and files.get(name.removeprefix("orthohmm/"))!=sha:
                raise ValueError("Missing packaged module: "+name)
        for repo in (app,HERE):
            if git(repo,"rev-parse","HEAD")!=git(repo,"rev-parse","@{upstream}"):
                raise ValueError("Unpublished revision")
    command="""import json
import orthohmm.orthohmm as app
from orthohmm.search import engine,prefilter
import leidenalg._c_leiden as leiden
assert hasattr(prefilter._load_c_prefilter()[0],"coherent_reduced_targets_c")
assert engine.is_c_available()
print(json.dumps([app.__file__,leiden.__file__]))"""
    env=dict(os.environ,PYTHONPATH=os.pathsep.join([str(build),str(BUILD)]))
    import json
    package,leiden=json.loads(subprocess.check_output([sys.executable,"-c",command],env=env,cwd=REC,text=True))
    if Path(package).resolve().parent!=build/"orthohmm" or not Path(leiden).is_relative_to(BUILD):
        raise ValueError("Unverified build")
    info=dict(status=status,app=git(app,"rev-parse","HEAD"),research=git(HERE,"rev-parse","HEAD"),
             dirty=dirty,build=build.name,files=files,sources=sources,script=digest(__file__),
             leiden=digest(leiden),python=sys.version,driver=digest(HERE/"sim_cli.py"))
    write(receipt,info)
    print(status,info["app"],len(files),digest(receipt))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("build")
    p.add_argument("receipt")
    p.add_argument("--status",choices=("test","validation","frozen"),default="test")
    args=p.parse_args()
    freeze((REC/args.build).resolve(),REC/args.receipt,status=args.status)
