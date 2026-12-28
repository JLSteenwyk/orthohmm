"""R1042. Check the relocated diagnostic subset of a restored study, not full input coverage."""
import argparse
from csv import DictReader
from hashlib import sha256
import json
import os
from pathlib import Path
import shutil


ROOT = "recall_20261225"
TREE = Path(ROOT)/"results/R815-qfo"
HERE = Path(__file__).resolve().parent


def pairs():
    """Return the extra copy and its independent comparison path under benchmarks/work."""
    primary = Path(ROOT)/"production"
    results = Path(ROOT)/"results"
    qfo = primary/"R541C-qfo-seq"
    arrays = ["orthohmm_working_res/high_sensitivity_checkpoint/hit_"+stem+".npy"
              for stem in ("queries","scores","targets")]
    graph = [*arrays,"orthohmm_working_res/orthohmm_edges.txt"]
    core = ["hierarchical_orthogroups","pairwise_orthologs","pairwise_orthologs_confidence",
            "reconciliation_nodes","root_hogs"]
    files = {}

    def add(dst,src,names):
        for name in names:
            path = dst/"out"/name
            if path in files:
                raise ValueError("Repeated destination")
            files[path] = src/"out"/name

    def products(dst,src,recovery=True):
        names = core+["recovery"] if recovery else core
        add(dst,src,["orthohmm_phylogeny/orthohmm_"+v+".tsv" for v in names])

    for job in (109282,110010):
        add(primary/f"failed_{job}_R541C-qfo-seq",qfo,graph)
    for job,mode in ((110455,"seq"),(110455,"phy"),(110740,"seq")):
        add(results/f"failed_{job}_R743-qfo"/mode,qfo,graph)
    add(results/"R768c-qfo",qfo,arrays)
    add(results/"R768d-qfo",qfo,graph)
    for mode in ("seq","phy"):
        add(results/"R892-qfo"/mode,qfo,graph)
    for name in ("R661-qfo","R819-qfo"):
        products(results/name,Path("speed_20261221/head35/verify36/qfo-phy/new/result"),False)
    for name in ("R812-qfo","R892-qfo/phy"):
        products(results/name,primary/"R139-qfo-phy")
    for study,phy,seq in (("ob",142,145),("three",143,146),("ygob",140,141)):
        for mode,n in (("seq",seq),("phy",phy)):
            ref = Path(ROOT)/"confirmation"/f"R{n}-{study}-{mode}"
            folder = results/("R743-"+study)/mode
            add(folder,ref,graph)
            if mode=="phy":
                products(folder,ref)
    if len(files)!=99:
        raise ValueError("Storage scope")
    return files


def fingerprint(path):
    if not path.is_file():
        raise ValueError("Missing file: "+str(path))
    h = sha256()
    count = 0
    stat = path.stat()
    with path.open("rb") as handle:
        for chunk in iter(lambda:handle.read(2**20),b""):
            count += len(chunk)
            h.update(chunk)
    after = path.stat()
    if (not count or count!=after.st_size or not os.path.samestat(stat,after)
            or stat.st_mtime_ns!=after.st_mtime_ns):
        raise ValueError("File changed: "+str(path))
    return count,h.hexdigest()


def copies(root,paths,linked):
    known = {}
    data = []
    for src,ref in sorted(paths.items()):
        p = root/src
        if linked and (not p.is_symlink() or p.samefile(root/ref)):
            raise ValueError("No independent diagnostic copy")
        if not linked and (p.resolve()!=root.resolve()/src or (root/ref).resolve()!=root.resolve()/ref):
            raise ValueError("Restore by value: "+str(src))
        if ref not in known:
            known[ref] = fingerprint(root/ref)
        size,sha = fingerprint(p)
        if known[ref]!=(size,sha):
            raise ValueError("Different data: "+str(src))
        data.append(dict(path=str(src),identical_to=str(ref),bytes=size,sha256=sha))
    return data


def tree(root,receipt,linked):
    folder = root/TREE
    if not folder.is_dir() or folder.is_symlink()!=linked or (
            not linked and folder.resolve()!=root.resolve()/TREE):
        raise ValueError("Unexpected storage for R815")
    path = folder/"verified.json"
    if fingerprint(path)[1]!=receipt:
        raise ValueError("R815 receipt")
    expected = json.loads(path.read_text())["files"]
    keys = len(expected)
    if not keys:
        raise ValueError("Empty R815 receipt")
    h = sha256()
    files = total = 0
    # Hash sorted paths too. A rename is a change, even if all bytes survived.
    for item in sorted(folder.rglob("*")):
        if item.is_symlink():
            raise ValueError("Nested link in R815")
        if item.is_dir():
            continue
        key = item.relative_to(folder).as_posix()
        size,sha = fingerprint(item)
        if key in expected and sha!=expected.pop(key):
            raise ValueError("R815 product changed: "+key)
        files += 1
        total += size
        h.update(json.dumps([key,size,sha],separators=(",",":")).encode()+b"\n")
    if expected:
        raise ValueError("R815 incomplete")
    return [dict(path=str(TREE),files=files,bytes=total,receipt=receipt,tracked=keys,sha256=h.hexdigest())]


def rows(path):
    with path.open() as f:
        return list(DictReader(f,delimiter="\t"))


def inventory(root,linked):
    job, = rows(HERE/"R815_jobs.tsv")
    return {"copies":copies(root,pairs(),linked),"tree":tree(root,job["sha256"],linked)}


def restored(root):
    for key,data in inventory(root,False).items():
        prior = rows(HERE/("R1042_"+key+".tsv"))
        if (len(data)!=len(prior) or any(old!={"dataset":"all",**{k:str(v) for k,v in new.items()}}
                                        for old,new in zip(prior,data))):
            raise ValueError("Restored inventory differs: "+key)
        print(key,len(data),sum(r["bytes"] for r in data),"bytes")


def run(name):
    from common import REC, WORK, digest, task_cpus, write
    from report import table
    if name!="R1042-all" or task_cpus()!=1 or shutil.disk_usage(REC).free<190*2**30:
        raise ValueError("Resource or label")
    data = inventory(WORK,True)
    dest = REC/"results"/name
    dest.mkdir()
    for k,v in data.items():
        table(dest/(k+".tsv"),v)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset="all",script=digest(__file__),
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--check",type=Path,metavar="WORK")
    mode.add_argument("--collect",choices=["R1042-all"])
    args = parser.parse_args()
    if args.check is not None:
        restored(args.check)
    else:
        run(args.collect)
