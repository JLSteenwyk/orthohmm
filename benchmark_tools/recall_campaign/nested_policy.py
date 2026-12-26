"""R479. Retain native assignments. Only local witnesses inside the species LCA count."""
import os
import sys

import numpy as np
import nested_witness as model
from common import HERE,REC,digest,timed,write
from panel import rows
from partial_review import source
from reference import Dataset
from report import table
from scores import Outcome
from screen_combine import cache
from screen_divergence import assess
from screen_islands import controls


def proposals(z):
    high = z["left"]+z["right"]>=2
    bilateral = (z["left"]>0)&(z["right"]>0)
    clear = z["rival"]==0
    k = z["keys"]
    core = {"repeated":high,"bilateral":bilateral,"clear_repeat":high&clear}
    for name,test in core.items():
        yield name,k[test]
    single = ~high&(z["blocked"]==0)
    for tag,v in (("native",single),("clear",single&clear),
            ("lead",single&clear&(z["best"]>0)),("mutual",single&(z["best"]==2)),
            ("margin",single&clear&(z["margin"]>0))):
        for suffix,use in (("",v),("_vacant",v&(z["open_slots"]==2)),
                           ("_majority",v&(2*z["votes"]>z["possible"])),
                           ("_pure",v&(z["votes"]==z["possible"]))):
            label = tag+suffix
            yield label,k[use]
            for name,base in core.items():
                yield name+"+"+label,k[base|use]


def run(dest):
    model.policy.graph.validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"load"):
        d = Dataset("qfo")
        job, = rows(HERE/"R478b_jobs.tsv")
        receipt = source(REC/"results/R478b-qfo",job["sha256"])
        control = cache(d,"R478","paths")
        z = cache(d,"R478b","paths")
        if (receipt["code"]!=digest(model.__file__) or z.keys()!=control.keys() or
             any(not np.array_equal(v,control[k]) for k,v in z.items())):
            raise ValueError("Non-equivalent evidence")
        source0 = cache(d,"R135","phy")
        old = controls(d)[-1]["phy"]
        baseline = [Outcome(r,pairs=source0["keys"]) for r in d.refs]
    with timed(clock,"results"):
        output = assess(d,source0,baseline,old,proposals(z))
        if len(output)!=3*83:
            raise ValueError("Incomplete panel")
        table(dest/"scores.tsv",output)
    write(dest/"verified.json",dict(dataset=d.name,job=os.environ["SLURM_JOB_ID"],clock=clock,
          policy=digest(__file__),method=digest(model.__file__),receipt=job["sha256"],
          files={"scores.tsv":digest(dest/"scores.tsv")}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
