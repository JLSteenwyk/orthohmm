"""R836. Use the stock graph runner with a passive secondary search observer."""
import os
import shutil
import sys
from unittest.mock import patch

from common import HERE,REC,digest,read,task_cpus,write
from panel import rows
import stock_graph as stock


WORKER = stock.WORKER
EXE = HERE/"stock_capture.py"
ENV = stock.stock.environment


def environment(dest):
    setup = ENV(dest)
    worker = dest/"stock_worker.py"
    shutil.copyfile(WORKER,worker)
    pin, = rows(HERE/"R835_boundary.tsv")
    if digest(worker)!=pin["worker"] or setup[2]["leiden"]!=pin["stock"]:
        raise ValueError("Changed reference implementation")
    write(dest/"observer.json",dict(worker=digest(worker),observer=digest(EXE),
          driver=digest(__file__),stock=digest(stock.__file__),job=os.environ["SLURM_JOB_ID"]))
    return setup


def run(label):
    if task_cpus()!=4 or label.split("-")[1]!="qfo":
        raise ValueError("Fixed QfO protocol")
    with patch.object(stock.stock,"environment",environment),patch.object(stock,"WORKER",EXE):
        stock.run(label)
    root = REC/"results"/label
    if read(root/"verified.json")["worker"]!=digest(EXE):
        raise ValueError("Unexpected observer")


if __name__=="__main__":
    run(sys.argv[1])
