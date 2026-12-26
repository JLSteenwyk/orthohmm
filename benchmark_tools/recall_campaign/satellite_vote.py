"""R057. Hold gene trees fixed; broaden satellite support only with independent votes."""
import argparse
import os
import time

import numpy as np
from common import REC,WORKING,digest,read,timed,write,equivalent
from reference import Dataset,contains,packed
from report import table
from screen_combine import cache
from screen_inparalogs import addition
from screen_islands import controls
from scores import Outcome
from stages import checked


def anchors(d,tree):
    links=read(d.out/WORKING/"phylogeny_candidate_merges.json")
    source=np.full(d.n,-1,np.int32)
    upper=tree["keys"][(tree["codes"]==1)|(tree["codes"]==5)]
    y=tree["keys"][tree["postroot"]]
    alts=[cache(d,"R033c",label)["keys"] for label in ("midpoint","min_variance")]
    x=[]
    sizes=[]
    for i,r in enumerate(links):
        a=np.array([d.ids[g] for g in r["source_genes"]])
        b=np.array([d.ids[g] for g in r["target_genes"]])
        if np.any(source[a]!=-1):
            raise ValueError("Repeated satellite")
        source[a]=i
        q=packed(a[:,None],b[None,:],d.n).ravel()
        x.append(q)
        sizes.append(len(q))
    keys=np.concatenate(x)
    start=np.cumsum(sizes)-sizes
    def count(mask):
        return np.add.reduceat(mask.astype(np.int32),start)
    support=contains(upper,keys)
    available=contains(y,keys)
    a,b=[contains(alt,keys) for alt in alts]
    values={field:np.array([r[field] if r[field] is not None else np.inf for r in links])
            for field in ("margin","support","forward_average","reverse_average","forward_coverage",
                          "reverse_coverage","species_overlap_fraction","source_size","target_size")}
    return source,dict(values,high=count(support),medium=count(available),both=count(a&b&available),
               alternate=count((a|b)&available),size=np.array(sizes))


def definitions(data):
    m=data["medium"]
    support=data["support"]
    margin=data["margin"]
    average=np.minimum(data["forward_average"],data["reverse_average"])
    density=np.minimum(data["forward_coverage"],data["reverse_coverage"])
    yield "none",np.zeros(len(m),bool)
    yield "all",np.ones(len(m),bool)
    for title,cue in (("medium",m>0),("two",m>=2),("share",m>=.1*data["size"]),
                      ("overlap",data["species_overlap_fraction"]<1),
                      ("alternate",data["alternate"]>0),("both",data["both"]>0)):
        yield title,cue
        for threshold in (1.5,2.,3.):
            term=title+"_"+str(threshold)
            yield term+"_margin",cue&(margin>=threshold)
            yield term+"_average",cue&(average>=threshold)
            yield term+"_density",cue&(density>=threshold)
            yield term+"_support",cue&(support>=threshold)
            yield term+"_specific",cue&(margin>=threshold)&(average>=threshold)
            yield term+"_small",cue&(margin>=threshold)&(data["source_size"]<=2)
        yield title+"_disjoint",cue&(data["species_overlap_fraction"]==0)
        yield title+"_covered",cue&(data["species_overlap_fraction"]==1)


def assignment(root,source,supported):
    detached=(source>=0)&~supported[source]
    return np.where(detached,(source.astype(np.int64)+1)*(int(root.max())+1)+root,root)


def run(d,dest,clock):
    with timed(clock,"input"):
        pre,seq,can,phy,before=controls(d)
        tree=checked(REC/f"results/R004-{d.name}","layers.npz","sha")
        extra=tree["keys"][tree["postroot"]&~tree["retained"]]
        a,b=np.divmod(extra,d.n)
    with timed(clock,"score"):
        src,ev=anchors(d,tree)
        supported=ev["high"]>0
        np.savez(dest/"satellites.npz",source=src,**ev)
        test=assignment(tree["root"],src,supported)
        if not equivalent(phy,np.unique(test,return_inverse=True)[1]):
            raise ValueError("Control differs")
        rows=[]
        for name,vote in definitions(ev):
            w,c=time.monotonic(),time.process_time()
            accepted=supported|vote
            labels=assignment(tree["root"],src,accepted)
            keys=extra[labels[a]==labels[b]]
            if not d.refs[0].qfo:
                labels=np.unique(labels,return_inverse=True)[1]
            results=[]
            for r,base in zip(d.refs,before["phy"]):
                new=addition(r,base,keys) if r.qfo else Outcome(r,groups=labels)
                diff=new.change(base)
                results.append((diff["added_tp"],diff["added_fp"]))
                rows.append(dict(experiment=name,mode="phy",endpoint=r.name,**new.summary,**diff,
                                additional=int((~supported&accepted).sum()),added=len(keys),
                                wall_s=time.monotonic()-w,cpu_s=time.process_time()-c))
            print(name,len(keys),results,flush=True)
    table(dest/"scores.tsv",rows)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=d.name,clock=clock,
          code=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("dataset")
    p.add_argument("run")
    args=p.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    clock={}
    with timed(clock,"dataset"):
        d=Dataset(args.dataset)
    run(d,dest,clock)
