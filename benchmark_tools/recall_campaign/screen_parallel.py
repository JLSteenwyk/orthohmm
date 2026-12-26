"""R202: full panel accounting for R201 lineage proposals."""
import os
import sys
import numpy as np
import orthohmm.orthohmm
import leidenalg._c_leiden
import lineage_votes as lv
from orthohmm.recovery_evidence import Leaders
from common import REC,timed,write,digest
from reference import Dataset
from report import table
from scores import Outcome,group_stats
from screen_combine import cache
from screen_islands import controls
from stress_cli import validate


def run(d,dest,method=lv):
    validate()
    dest.mkdir()
    clock={}
    with timed(clock,"data"):
        original=controls(d)[-1]["seq"]
        prior=cache(d,"R201","prior")
        h=Leaders(*(prior[k] for k in ("offset","target","score","runner")))
        g=prior["groups"]
        current=[Outcome(r,groups=g) for r in d.refs]
        native=group_stats(g,d.sp)["cross_pairs"]
    rows=[]
    with timed(clock,"screen"):
        for margin in ("5","15"):
            for index in ("parallel_","triangle_","repeated_triangle_"):
                graph=index+margin
                comp=cache(d,"R201",graph)["components"]
                args=() if method is lv else (prior["x"],prior["y"],prior["gap"])
                for label,after,num in method.plans(g,d.sp,h,comp,*args):
                    counts=group_stats(after,d.sp)
                    for r,b,o in zip(d.refs,original,current):
                        outcome=Outcome(r,groups=after)
                        diff=outcome.change(o)
                        if diff["added_tp"] or diff["added_fp"]:
                            raise ValueError("Split made new calls")
                        rows.append(dict(experiment=graph+"_"+label,mode="seq",endpoint=r.name,
                                 **outcome.summary,**outcome.change(b),affected=num,**counts,
                                 lost_cross=native-counts["cross_pairs"],pruned_tp=diff["lost_tp"],
                                 pruned_fp=diff["removed_fp"],step_f=diff["delta_f1"]))
                print(graph,len(rows),flush=True)
    table(dest/"scores.tsv",rows)
    write(dest/"verified.json",dict(dataset=d.name,job=os.environ["SLURM_JOB_ID"],clock=clock,
          source=digest(__file__),method=digest(method.__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(Dataset(sys.argv[1]),REC/"results"/sys.argv[2])
