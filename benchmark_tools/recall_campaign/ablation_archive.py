"""R1044. Verify two representations of 48 derived, untimed ablation tables."""
import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import shutil
import subprocess

from storage_check import fingerprint, rows


HERE = Path(__file__).resolve().parent
RUNS = ("R660", "R663", "R664", "R797", "R798", "R799", "R813", "R814",
        "R820", "R821", "R822", "R823")
STEMS = ("hierarchical_orthogroups", "reconciliation_nodes",
         "pairwise_orthologs", "pairwise_orthologs_confidence")
ARCHIVE = "compressed-ablations-20261228"


def paths():
    for run in RUNS:
        for stem in STEMS:
            yield run, Path("out/orthohmm_phylogeny")/("orthohmm_"+stem+".tsv")


def decoded(path):
    h = sha256()
    size = 0
    with subprocess.Popen(["zstd", "-dcq", "--", path], stdout=subprocess.PIPE) as decoder:
        for block in iter(lambda: decoder.stdout.read(2**20), b""):
            h.update(block)
            size += len(block)
    if decoder.returncode or not size:
        raise ValueError("Cannot decode "+str(path))
    return size, h.hexdigest()


def collect(root):
    store = (root/ARCHIVE).resolve(strict=True)
    items = []
    for run, rel in paths():
        key = Path(run+"-qfo")/rel
        base = root/"results"/key.parts[0]
        job, = (r for r in rows(HERE/(run+"_jobs.tsv")) if r["dataset"]=="qfo")
        raw = (base/"verified.json").read_bytes()
        source = json.loads(raw)
        if (sha256(raw).hexdigest()!=job["sha256"] or source["dataset"]!="qfo" or
                str(source["job"])!=job["job"] or job["run"]!=run):
            raise ValueError("Ablation receipt does not match "+run)
        plain = base/rel
        packed = (store/key).with_suffix(".tsv.zst")
        if (not plain.is_symlink() or packed.resolve()!=packed or
                plain.stat().st_dev==packed.stat().st_dev):
            raise ValueError("Expected two devices: "+str(key))
        n, h = fingerprint(plain)
        if h!=source["files"][str(rel)] or decoded(packed)!=(n,h):
            raise ValueError("Ablation copies disagree: "+str(key))
        m, g = fingerprint(packed)
        items.append(dict(source_run=run,source_job=job["job"],path=str(key),bytes=n,sha256=h,
                          archive_bytes=m,archive_sha256=g))
    return items


def check(root, records, packed=False):
    root = root.resolve()
    if len(records)!=len(RUNS)*len(STEMS):
        raise ValueError("Incomplete inventory")
    total = 0
    for (run, rel), item in zip(paths(), records):
        key = Path(run+"-qfo")/rel
        if item["path"]!=str(key) or item["source_run"]!=run:
            raise ValueError("Unexpected path or order")
        path = (root/key).with_suffix(".tsv.zst") if packed else root/key
        if path.resolve()!=path:
            raise ValueError("Restore by value: "+str(path))
        if packed and fingerprint(path)!=(int(item["archive_bytes"]),item["archive_sha256"]):
            raise ValueError("Archive bytes changed: "+str(key))
        n, h = decoded(path) if packed else fingerprint(path)
        if (n,h)!=(int(item["bytes"]),item["sha256"]):
            raise ValueError("Original bytes changed: "+str(key))
        total += n
    return total


def run(label):
    from common import REC, digest, task_cpus, write
    from report import table
    if label!="R1044-all" or task_cpus()!=1 or shutil.disk_usage(REC).free<190*2**30:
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
    options.add_argument("--collect",choices=["R1044-all"])
    options.add_argument("--check",type=Path,metavar="RESULTS")
    options.add_argument("--compressed",type=Path,metavar="ARCHIVE")
    args = parser.parse_args()
    if args.collect:
        run(args.collect)
    else:
        inventory = rows(HERE/"R1044_files.tsv")
        total = check(args.check or args.compressed, inventory, args.compressed is not None)
        print(len(inventory), "files,", total, "original bytes")
