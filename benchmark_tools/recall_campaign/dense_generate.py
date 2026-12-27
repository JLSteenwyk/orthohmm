"""R751. Run the small generator subset of the evidence packet in the R750 venv."""
import os
import shutil
import subprocess
import sys

import audit_bundle as packet
import broad_environment
from common import HERE, REC, digest, read, task_cpus, write
import reader_env
from report import table
from validation_register import records


BUNDLE = ("common.py","burst_panel.py","order_panel.py","report.py","panel.py","endpoint_tables.py",
          "validation_register.py","dense_cases.py","R703_studies.tsv","BEST_CONFIG.json")


def generate(name):
    _,label = name.split("-")
    if task_cpus()!=1 or label not in {f"p{j}" for j in range(8)}:
        raise ValueError("One published seed per job")
    dest = REC/"results"/name
    if shutil.disk_usage(dest.parent).free<200*1024**3:
        raise ValueError("Insufficient space")
    dest.mkdir()
    setup = dest.parent/"R750-all"
    proof = setup/"verified.json"
    source, = records("R750_jobs")
    if (digest(proof)!=source["sha256"] or read(proof)["driver"]!=digest(reader_env.__file__)
            or digest(setup/"inventory.tsv")!=read(proof)["files"]["inventory.tsv"]
            or digest(setup/"dependencies.json")!=read(proof)["files"]["dependencies.json"]):
        raise ValueError("Different simulator")
    broad_environment.check(records("R750_inventory"))
    exe = str(setup/"venv/bin/python")
    env = reader_env.isolated(dest)
    env.update(OH_ARCHIVE=str(dest/"absent"))
    folder = dest/"packet"/packet.SUBDIR
    folder.mkdir(parents=True)
    for f in BUNDLE:
        if packet.SUBDIR/f not in packet.paths():
            raise ValueError("Not in packet")
        shutil.copyfile(HERE/f,folder/f)
    pin = {f:digest(folder/f) for f in BUNDLE}
    raw = dest/"raw"
    seed = 73265301+int(label[1:])
    subprocess.run([exe,"-B",str(folder/"dense_cases.py"),str(raw),str(seed)],
                   env=env,cwd=dest,check=True)
    cases = []
    for t in records("R703_studies",dataset=label):
        base = raw/str(seed)/f'{t["condition"]}_{seed}'
        truth = base/"truth.json"
        doc = read(truth)
        if (digest(truth)!=t["truth_sha256"] or doc["species_tree"]!=t["tree"] or
                doc["chronology"]!=t["history"] or len(doc["prepared_inputs"])!=int(t["taxa"])
                or any(digest(base/r["path"])!=r["sha256"] for r in doc["prepared_inputs"])):
            raise ValueError("Unreproducible")
        cases.append(dict(seed=seed,taxa=t["taxa"],genes=doc["extant_genes"],
                          pairs=len(doc["ortholog_pairs"]),truth_sha256=digest(truth)))
    if len(cases)!=4 or any(digest(folder/f)!=pin[f] for f in pin):
        raise ValueError("Incomplete generation")
    out = dest/"cases.tsv"
    table(out,cases)
    write(dest/"verified.json",dict(dataset=label,job=os.environ["SLURM_JOB_ID"],seed=seed,
          driver=digest(__file__),setup=digest(proof),packet=pin,files={out.name:digest(out)}))


if __name__=="__main__":
    generate(sys.argv[1])
