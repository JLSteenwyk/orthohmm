"""R1023. Isolated reconstruction of six input designs; discard only regenerated copies."""
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

from common import ARCHIVE, HERE, REC, WORK, digest, task_cpus, write
import input_catalog as catalog
import input_replay as replay
from panel import rows
from report import table


SUPPORT = ("__init__.py", "prepare_ygob_validation.py", "audit_ygob_overlap.py",
           "orthobench_stage_diagnostics.py")
SUBSET = ("R696_inputs.tsv", "R1022_files.tsv", "R1022_downloads.tsv", "input_replay.py",
          "standalone_check.py")


def downloads(work):
    source = work/"downloads"
    source.mkdir()
    db = catalog.receipt("three_kingdoms_sources_20260918")
    originals = {r["source_url"]: Path(r["files"]["compressed"]["path"]) for r in db["inputs"]}
    for r in rows(HERE/"R1022_downloads.tsv"):
        k = r["name"]
        if r["study"] == "ob":
            # These twelve FASTAs also match the independently retrieved Git blobs.
            f = ARCHIVE/"benchmarks/results/orthofinder_v3_diamond/input"/k
        elif r["study"] == "three":
            f = originals[r["url"]]
        elif r["study"] == "ygob":
            f = WORK/"independent_ygob_v7"/k
        else:
            f = WORK/"qfo_corrected_source_20260917"/k
        if not f.is_file() or f.stat().st_size != int(r["bytes"]):
            raise ValueError(f"Source no longer available: {k}")
        (source/k).symlink_to(f)
    return source


def run(label):
    if task_cpus()!=1 or not label.endswith("-all") or shutil.disk_usage(REC).free<200*2**30:
        raise ValueError("Check allocation and free space")
    out = REC/"results"/label
    out.mkdir()
    deps = {HERE/k for k in SUBSET} | {HERE.parent/k for k in SUPPORT}
    fingerprints = {k.name:digest(k) for k in deps}
    cases = []
    with TemporaryDirectory(dir=out) as root:
        work = Path(root)
        source = downloads(work)
        module = work/"benchmark_tools/recall_campaign"
        module.mkdir(parents=True)
        for path in deps:
            shutil.copyfile(path, work/path.relative_to(HERE.parents[1]))
        for design in ("ob4", "ob8", "ob", "qfo", "three", "ygob"):
            print(design, flush=True)
            with TemporaryDirectory(dir=work) as dest:
                # Test only the portable files, with no package or study paths on PYTHONPATH.
                cmd = 'import input_replay,json,sys,pathlib; print(json.dumps(input_replay.stage(' \
                      'sys.argv[1],pathlib.Path(sys.argv[2]),pathlib.Path(sys.argv[3]))))'
                result = subprocess.check_output([sys.executable,"-B","-c",cmd,design,str(source),dest+"/new"],
                                                 cwd=module, text=True,
                                                 env={k:v for k,v in os.environ.items() if k!="PYTHONPATH"})
                cases.extend(json.loads(result))
    if len(cases)!=130 or fingerprints!={k.name:digest(k) for k in deps}:
        raise ValueError("Partial coverage or changed code")
    table(out/"inputs.tsv", cases)
    write(out/"verified.json",dict(job=os.environ["SLURM_JOB_ID"], dataset="all",
          script=digest(__file__), catalog=digest(catalog.__file__), sources=fingerprints,
          reference=replay.PILLARS, files={"inputs.tsv":digest(out/"inputs.tsv")}))


if __name__ == "__main__":
    run(sys.argv[1])
