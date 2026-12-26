"""R441 / R441i. Screen matched-site evidence in each orthology source, not on transfers."""
import os
import sys
import time
from types import SimpleNamespace

import numpy as np

import contrast_effect as study
import disjoint_events as fixed
import event_score as policy
from common import REC,digest,write,timed
from panel import rows
from reference import Dataset
from screen_combine import cache
from screen_divergence import assess
from scores import Outcome
from report import table


def masks(sites):
    count,observed,_,common,direct,allow = sites.T
    ready = (count>0)&(observed==count)
    single = (count==0)&(common>=48)
    scores = {"direct":direct,"young":allow}
    yield "none",common>=0
    for key,v in scores.items():
        for n in (0,1,2,3):
            confident = ready&(v>n)
            yield f"{key}.{n}.all",confident|single
            yield f"{key}.{n}.test",confident
            yield f"{key}.{n}.veto",(observed==0)|(v>=-n)


def external_rules(z):
    eligible = z["valid"] & (z["votes"]>=3)
    rules = []
    for name,k in (("narrow",1.5),("band",2.),("any",None)):
        valid = z["strict"].copy()
        if k:
            valid &= eligible & (z["local"]>=1./k)&(z["local"]<=k)
        for tag,h in (("both",z["rbh"]),("one",z["direct"]),("tree",z["strict"])):
            rules.append((name+"_"+tag,valid&h))
    for guard,mask in masks(z["site"]):
        for rule,witness in rules:
            yield rule+":"+guard,mask&witness


def internal_rules(z):
    hit,margin,_,cross,*_ = z["align"].T
    clear = (cross<=0)&~z["contradicted"]&(hit>0)
    rules = []
    for tag in ("weak70","weak90"):
        for level,required in (("strict",7),("certain",3)):
            use = clear&(z[tag]>=required)
            rules.append((tag+"_"+level,use))
            rules.append((tag+"_"+level+"_leader",use&(margin>0)))
    for guard,mask in masks(z["site"]):
        for rule,witness in rules:
            yield rule+":"+guard,mask&witness


def variants(g,sp,z):
    state = policy.merge.inventory(g,sp,z["keys"])
    order = policy.rank(z)
    for label,valid in external_rules(z):
        t,c = time.monotonic(),time.process_time()
        idx = order[valid[order]]
        new,keys,joins = policy.merge.selected(g,z["keys"],state,idx,4)
        yield label,new,keys,joins,dict(proposed=len(idx),wall_s=time.monotonic()-t,cpu_s=time.process_time()-c)


def score_internal(d,source,control,z,dest):
    current = [Outcome(r,pairs=source["keys"]) for r in d.refs]
    it = ((name,z["keys"][take]) for name,take in internal_rules(z))
    table(dest/"scores.tsv",assess(d,source,current,control,it))


def run(name,dest,inside):
    study.method.validate()
    stamp = study.inputs(name)
    dest.mkdir()
    clock = {}
    with timed(clock,"setup"):
        d = Dataset(name)
        source = cache(d,"R135","phy")
        control = policy.controls(d)[-1]["phy"]
        z = study.internal(d,source) if inside else study.external(d,source)
    with timed(clock,"screen"):
        if inside:
            score_internal(d,source,control,z,dest)
            key,ab = "weak70_strict_leader:none",fixed.B
        else:
            policy.score(d,dest,source,control,variants(source["groups"],d.sp,z))
            key,ab = "narrow_both:none",fixed.A
        reference = [r for r in rows(dest/"scores.tsv") if r["experiment"]==key]
        for ref in d.refs:
            data, = (r for r in reference if r["endpoint"]==ref.name)
            run_ = SimpleNamespace(summary={k:float(data[k]) for k in ("tp","fp","fn","precision","recall","f1")})
            fixed.reproduce(ab,ref,run_,int(data["extra_pairs"]))
    write(dest/"verified.json",dict(dataset=name,job=os.environ["SLURM_JOB_ID"],clock=clock,
         code=digest(__file__),method=digest(study.__file__),input=stamp,inside=inside,
         files={"scores.tsv":digest(dest/"scores.tsv")}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2],len(sys.argv)>3 and sys.argv[3]=="internal")
