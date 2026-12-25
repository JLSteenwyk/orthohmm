"""Link auxiliary and single-dataset diagnostics to job receipts."""
import argparse
from common import REC, HERE, read, digest
from report import table
from panel import rows
from screen_report import cost


def collect(run,datasets,files):
    data={name:[] for name in files}
    stats=[]
    for d in datasets:
        base=REC/f"results/{run}-{d}"
        receipt=base/"verified.json"
        summary=read(receipt)
        assert summary["dataset"]==d
        stats.append(dict(run=run,dataset=d,**cost(receipt)))
        for name in files:
            file=base/(name+".tsv")
            if summary["files"][file.name]!=digest(file):
                raise ValueError("Changed input")
            for r in rows(file):
                data[name].append(dict(dataset=d,**r))
    table(HERE/f"{run}_jobs.tsv",stats)
    for name,values in data.items():
        table(HERE/f"{run}_{name}.tsv",values)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("run")
    p.add_argument("files",nargs="+")
    p.add_argument("--datasets",nargs="+",default=["ob","three","qfo"])
    args=p.parse_args()
    collect(args.run,args.datasets,args.files)
