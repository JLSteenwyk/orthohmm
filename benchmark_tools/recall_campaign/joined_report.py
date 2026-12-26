"""Bind the two-direction verification, exposure replay, and real-data contrasts."""
import numpy as np

from common import HERE, REC, digest, read
from other_reports import collect
from panel import rows
from report import table
from spaced_report import decision,simulation


def evidence(label):
    sets=["ob","three","qfo"]
    collect(label,sets,[])
    counts=[]
    totals=[]
    for d in sets:
        root=REC/f"results/{label}-{d}"
        v=read(root/"verified.json")
        for k in ("counts.tsv","evidence.npz"):
            if digest(root/k)!=v["files"][k]:
                raise ValueError("Changed search result")
        raw=list(rows(root/"counts.tsv"))
        if len({(r["mode"],r["base"]) for r in raw if r["dataset"]==d})!=6 or len(raw)!=6:
            raise ValueError("Incomplete matching panel")
        counts.extend(raw)
        with np.load(root/"evidence.npz") as data:
            if (np.any(np.diff(data["keys"])<=0) or len(data["keys"])!=v["directed"]
                    or int(np.count_nonzero(data["evalue"]<1e-4))!=v["significant"]):
                raise ValueError("Unverified evidence count")
        totals.append(dict(dataset=d,**{k:v[k] for k in ("cpus","directed","spaced","previous","significant","novel")},
            **{"search_"+k:value for k,value in v["clock"]["search"].items()}))
    table(HERE/f"{label}_counts.tsv",counts)
    table(HERE/f"{label}_summary.tsv",totals)


if __name__=="__main__":
    evidence("R190")
    decision("R192",simulation("R191"))
