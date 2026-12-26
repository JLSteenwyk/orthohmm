"""R194. Can tree-consistent speciation blocks restore large shattered families?"""
import os
import sys
import time
import numpy as np

from common import REC, digest, timed, write
from copy_clock import project
from reference import Dataset
from report import table
from scores import Outcome
from screen_combine import cache
from screen_islands import controls
from screen_outgroup import score


def policies(f):
    valid=f["famsa"]&(f["new"]>0)
    clean=f["clean"]>0
    parallel=f["parallel"]>0
    clades=f["clades"]>=2
    context=parallel|(f["extends"]>0)
    supported=f["support"]>=.9
    coherence=dict(species=valid,clean=clean,context=context,parallel=parallel,
                   supported=supported,rich=clades,surrounded=clean&context)
    if "mafft" in f:
        both=(f["aligned"]>0)&f["mafft"]
        coherence.update(consensus=both,repeat_clean=both&clean&(f["stable"]>0),
                         repeat_context=both&context,repeat_dup=both&parallel&(f["common"]>0),
                         repeat_rich=both&clades)
    anchors=dict(no_anchor=valid,rbh=f["reciprocal"]>0,specific=f["seed"]>0,
                 majority=f["voted"]>0,multiple=f["reciprocal"]>=2,
                 dense=f["reciprocal"]*2>=f["area"])
    for name,flag in coherence.items():
        for suffix,a in anchors.items():
            yield name+":"+suffix,valid&flag&a


def variants(d,g,f,old,summary):
    for label,use in policies(f):
        t,c=time.monotonic(),time.process_time()
        keys=f["keys"][use[f["idx"]]]
        if len(keys)!=f["new"][use].sum():
            raise ValueError("Partial speciation")
        new,n=project(g,keys)
        stats=dict(wall_s=time.monotonic()-t,cpu_s=time.process_time()-c)
        for r,prior in zip(d.refs,old):
            if r.qfo:
                added=r.prediction(pairs=keys)&r.positive
                optimistic=Outcome(r,pred=prior.pred|added,fp=prior.fp)
            else:
                added=r.prediction(groups=new)&r.positive&~prior.pred
                optimistic=Outcome(r,pred=prior.pred|added,fp=prior.fp)
            summary.append(dict(experiment=label,endpoint=r.name,events=int(use.sum()),
                   eligible_pairs=len(keys),rescuable=int(added.sum()),
                   upper_f1=optimistic.score[2],upper_gain=optimistic.score[2]-prior.score[2]))
        yield label,new,keys,n,stats


def run(name,dest,source):
    dest.mkdir()
    clock={}
    with timed(clock,"inputs"):
        d=Dataset(name)
        f=cache(d,source,"blocks")
        chosen=cache(d,"R135","phy")
        prior=[Outcome(r,pairs=chosen["keys"]) if r.qfo else Outcome(r,groups=chosen["groups"]) for r in d.refs]
        control=controls(d)[-1]["phy"]
    with timed(clock,"score"):
        summary=[]
        score(d,dest,chosen,control,variants(d,chosen["groups"],f,prior,summary))
        table(dest/"ceiling.tsv",summary)
    write(dest/"verified.json",dict(dataset=name,job=os.environ["SLURM_JOB_ID"],clock=clock,
          source=digest(__file__),features=source,files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2],sys.argv[3])
