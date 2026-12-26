"""R521. Balanced fresh-process component timings, never a CLI comparator."""
import gc
import hashlib
import os
from pathlib import Path
import resource
import subprocess
import sys
import time
from unittest.mock import patch

import dendropy
import numpy as np
import tree_cost as t
from common import REC,digest,read,timed,write,task_cpus
from report import table

PARENT="frozen01"


def external(ds):
    folder,names,sp,labels,incoming,of,_,data,trees,prior=t.cross.evidence(ds)
    source=data["family"]
    needs,missing=t.cross.source.classify(data["size"],data["richness"],data["numbers"])
    if missing.any():
        raise ValueError("Incomplete source")
    i=int(np.argmax(data["size"]*needs*(data["size"]<=1250)))
    members=np.flatnonzero(source==i)
    row=trees[i]
    raw=t.cross.raw_tree(folder,row)
    owners={names[j]:labels[sp[j]] for j in members}
    token={incoming[j]:names[j] for j in members}
    if not 500<=len(members)<=1250 or len(token)!=len(members):
        raise ValueError("Stress tree")
    return dict(guide=of.as_string(schema="newick"),
                cases=[["external",owners,raw,[],None,token]],parent=prior)


def membership(rule):
    # Reconciliation consumes only these two lists. Unused upstream
    # margins can be infinite and cannot enter the strict JSON receipt.
    return [{k:r[k] for k in ("source_genes","target_genes")} for r in rule]


def spec(ds):
    data=t.inputs(ds)
    parts={}
    for scope,chosen in t.examples(data[-1]):
        cases=[]
        for name in chosen:
            ck,args,rule=t.prepare(name,data)
            cases.append([name,args[4],args[0],membership(rule),ck,None])
        parts[scope]=dict(guide=data[2].as_string(schema="newick"),cases=cases,parent=data[0]["tree"])
    if ds!="ygob":
        parts["stress"]=external(ds)
    return parts


def ready(part):
    guide=dendropy.Tree.get(data=part["guide"],schema="newick",preserve_underscores=True,rooting="force-rooted")
    for name,owners,raw,rules,ck,names in part["cases"]:
        yield (raw,name,tuple(sorted(owners)),guide,owners,t.cross.CONFIG,True,False,rules),ck,names


def trial(scope,cases):
    h=hashlib.sha256()
    sizes=[]
    cpu=wall=0
    gc.collect()
    for args,ck,tokens in cases:
        if tokens is not None:
            mapping=patch.object(t.pp,"_gene_tokens",lambda _:tokens)
            mapping.start()
        try:
            start,now=time.process_time_ns(),time.monotonic_ns()
            rooted,out=t.pp._choose_reconciliation(*args)
            cpu+=time.process_time_ns()-start
            wall+=time.monotonic_ns()-now
        finally:
            if tokens is not None:
                mapping.stop()
        if ck is None:
            ck=dict(raw_tree_sha256=t.sha(args[0]))
        h.update(t.verify("protected" if tokens is None else "extra",rooted,out,ck).encode())
        sizes.append(len(args[2]))
        del out
    return dict(scope=scope,n=len(sizes),largest=max(sizes),proteins=sum(sizes),
                cpu_s=cpu*1e-9,wall_s=wall*1e-9,rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                sha=h.hexdigest())


def child(specification,output,build):
    receipt=read(REC/(build+".json"))
    for mod in (t.lib,t.pp):
        path=Path(mod.__file__).resolve()
        if path.parent!=REC/build/"orthohmm" or receipt["files"][path.name]!=digest(path):
            raise ValueError("Invalid build")
    cases={k:list(ready(v)) for k,v in read(specification).items()}
    trial("warm",cases["base"][:1])
    result=[trial(k,cases[k]) for k in ("base","tail","stress") if k in cases]
    write(output,result)


def matched(items):
    for scope in dict.fromkeys(row["scope"] for row in items):
        subset=[r for r in items if r["scope"]==scope]
        if len({r["sha"] for r in subset})!=1 or len(subset)!=8:
            raise ValueError(("Scientific mismatch or missing trial",scope))
        old=sorted((r for r in subset if r["build"]==PARENT),key=lambda r:r["block"])
        new=sorted((r for r in subset if r["build"]!=PARENT),key=lambda r:r["block"])
        if ([r["block"] for r in new]!=list(range(4)) or
                [r["block"] for r in old]!=list(range(4)) or
                any(x["position"]+y["position"]!=1 for x,y in zip(old,new))):
            raise ValueError("Incorrect balance")
        for key in ("cpu_s","wall_s","rss_kib"):
            a,b=(np.array([r[key] for r in seq]) for seq in (old,new))
            yield dict(scope=scope,metric=key,n=old[0]["n"],largest=old[0]["largest"],
                 control=float(np.median(a)),candidate=float(np.median(b)),
                 median_ratio=float(np.median(b/a)),low=float(min(b/a)),high=float(max(b/a)),
                 better=int((a>b).sum()),pairs=len(a))


def run(ds,dest,candidate):
    t.cross.source.validate()
    if task_cpus()!=1 or candidate==PARENT:
        raise ValueError("Expect one CPU and one changed build")
    dest.mkdir()
    clock={}
    with timed(clock,"inputs"):
        origin=dest/"prepared.json"
        write(origin,spec(ds))
    jobs=[]
    stamps={k:digest(REC/(k+".json")) for k in (PARENT,candidate)}
    with timed(clock,"timing"):
        for i in range(4):
            order=(PARENT,candidate) if i%2==0 else (candidate,PARENT)
            for j,build in enumerate(order):
                env=dict(os.environ,PYTHONPATH=str(REC/build)+os.pathsep+os.environ["PYTHONPATH"])
                destfile=dest/f"trial-{i}-{j}.json"
                subprocess.run([sys.executable,__file__,"child",origin,destfile,build],env=env,check=True)
                for row in read(destfile):
                    jobs.append(dict(block=i,position=j,build=build,**row))
                print(i,j,build,flush=True)
    table(dest/"trials.tsv",jobs)
    table(dest/"matched.tsv",list(matched(jobs)))
    write(dest/"verified.json",dict(dataset=ds,job=os.environ["SLURM_JOB_ID"],clock=clock,
         code=digest(__file__),harness=digest(t.__file__),builds=stamps,worker=1,
         files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    if sys.argv[1]=="child":
        child(*sys.argv[2:])
    else:
        run(sys.argv[1],REC/"results"/sys.argv[2],sys.argv[3])
