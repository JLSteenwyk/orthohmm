"""R892. Research contrast only, not a standard stock receipt."""
import os
import shutil
import sys
from unittest.mock import patch

from common import HERE, REC, digest, read, task_cpus, write
import stock_observed as observed
from validation_register import records


WORKER = HERE/"lookup_worker.py"
PIN = HERE/"LOOKUP_CHALLENGE.md"
stock = observed.stock


def install(dest):
    setup = observed.ENV(dest)
    original, = records("R890b_boundary")
    for src,field in ((observed.WORKER,"worker"),(observed.EXE,"observer")):
        shutil.copyfile(src,dest/src.name)
        if digest(dest/src.name)!=original[field]:
            raise ValueError("Different observer or worker")
    if setup[2]["leiden"]!=original["stock"]:
        raise ValueError("Unexpected installed backend")
    write(dest/"observer.json",dict(worker=original["worker"],observer=digest(WORKER),
          capture=original["observer"],driver=digest(__file__),stock=digest(stock.__file__),
          plan=digest(PIN),job=os.environ["SLURM_JOB_ID"]))
    return setup


def run(label):
    if task_cpus()!=4 or label!="R892-qfo" or shutil.disk_usage(REC).free < 232*1024**3:
        raise ValueError("Expected 4 CPUs and at least 232 GiB free for the study")
    with patch.object(stock.stock,"environment",install),patch.object(stock,"WORKER",WORKER):
        stock.run(label)
    dest = REC/"results"/label
    if read(dest/"verified.json")["worker"]!=digest(WORKER):
        raise ValueError("Wrong scientific worker")


if __name__=="__main__":
    run(sys.argv[1])
