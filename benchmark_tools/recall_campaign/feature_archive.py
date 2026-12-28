"""R1046: independently verify the secondary tables and development arrays by value."""
import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import shutil

from ablation_archive import HERE, RUNS, STEMS, decoded, fingerprint, rows


ARCHIVE = "compressed-features-20261228"
ROOTS = "out/orthohmm_phylogeny/orthohmm_root_hogs.tsv"
FEATURES = {
    "R011":"novel", "R014":"features", "R023":"evidence", "R029":"witness",
    "R051":"support", "R119":"evidence", "R122":"events", "R170":"features",
    "R201":"prior", "R206":"target", "R469":"evidence", "R523":"network",
    "R599a":"rbnh", "R599b":"rbnh",
}


def paths():
    for run in RUNS:
        yield run, "qfo", ROOTS
    for dataset in ("ob","three","ygob"):
        for run in ("R660","R663","R664"):
            yield run, dataset, ROOTS
            for stem in STEMS:
                yield run, dataset, ROOTS.replace("root_hogs",stem)
    for run in ("R227b","R233"):
        for dataset in ("ob","three","qfo"):
            yield run, dataset, "emission.npy"
    for run,name in FEATURES.items():
        yield run, "qfo", name+".npz"


def measure(root, key, packed=False, linked=False):
    item = root/key
    if packed:
        item = item.with_suffix(item.suffix+".zst")
    if linked:
        if packed or not item.is_symlink():
            raise ValueError("Expected link to uncompressed copy")
    elif item.resolve()!=item:
        raise ValueError("Restore contents, not links")
    size, digest = fingerprint(item)
    if packed:
        n,h = decoded(item)
        return dict(bytes=n,sha256=h,archive_bytes=size,archive_sha256=digest)
    return dict(bytes=size,sha256=digest)


def collect(rec):
    results = rec/"results"
    store = (rec/ARCHIVE).resolve(strict=True)
    inventory = []
    for run, dataset, rel in paths():
        key = Path(run+"-"+dataset)/rel
        raw = (results/key.parts[0]/"verified.json").read_bytes()
        source = json.loads(raw)
        job, = (r for r in rows(HERE/(run+"_jobs.tsv")) if r["dataset"]==dataset)
        if (sha256(raw).hexdigest()!=job["sha256"] or job["run"]!=run
                or source["dataset"]!=dataset or str(source["job"])!=job["job"]):
            raise ValueError("Original receipt changed: "+str(key))
        if (results/key).stat().st_dev==store.stat().st_dev:
            raise ValueError("Copies must use separate devices")
        plain = measure(results,key,linked=True)
        copy = measure(store,key,packed=True)
        if plain["sha256"]!=source["files"][rel] or plain.items()-copy.items():
            raise ValueError("Source and copies differ: "+str(key))
        inventory.append(dict(path=str(key),source_run=run,source_job=job["job"],**copy))
    return inventory


def check(root, inventory, packed):
    expected = list(paths())
    if len(inventory)!=len(expected):
        raise ValueError("Incomplete inventory")
    total = 0
    for item,(run,dataset,relative) in zip(inventory,expected):
        key = Path(run+"-"+dataset)/relative
        if item["path"]!=str(key) or item["source_run"]!=run:
            raise ValueError("Different inventory")
        data = measure(root.resolve(),key,packed)
        if any(str(v)!=str(item[k]) for k,v in data.items()):
            raise ValueError("Different bytes: "+str(key))
        total += data["bytes"]
    return total


def run(label):
    from common import REC, digest, task_cpus, write
    from report import table
    if label!="R1046-all" or task_cpus()!=1 or shutil.disk_usage(REC).free<190*2**30:
        raise ValueError("Resource or label")
    data = collect(REC)
    out = REC/"results"/label
    out.mkdir()
    table(out/"files.tsv",data)
    write(out/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset="all",
          script=digest(__file__),files={"files.tsv":digest(out/"files.tsv")}))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    options = parser.add_mutually_exclusive_group(required=True)
    options.add_argument("--collect", choices=["R1046-all"])
    options.add_argument("--check", type=Path, metavar="RESULTS")
    options.add_argument("--compressed", type=Path, metavar="ARCHIVE")
    args = parser.parse_args()
    if args.collect:
        run(args.collect)
    else:
        inventory = rows(HERE/"R1046_files.tsv")
        total = check(args.check or args.compressed, inventory, args.compressed is not None)
        print(len(inventory), "files,", total, "original bytes")
