"""R044. Treat an alternate root as evidence about positive paralogy, not a blanket replacement."""
import argparse
import os
import time

import numpy as np
from common import REC,digest,read,write,timed
from reference import Dataset,contains
from report import table
from screen_combine import cache
from screen_conflicts import remove
from screen_inparalogs import addition
from scores import Outcome


def shifts(a,b,n,third):
    """New and lost LCA calls, with membership vetoed or retained in the other root."""
    key=a["keys"]
    use=~contains(b["keys"],key)
    changed=key[use]
    x,y=changed//n,changed%n
    xg,yg=b["groups"][x],b["groups"][y]
    conserved=contains(third["keys"],changed)
    return dict(keys=changed,high=a["high"][use],veto=(xg!=yg),conserved=conserved)


def rules(plus,minus):
    k=plus["keys"]
    drops=minus["keys"]
    same=~plus["veto"]
    gains={"none":np.zeros(len(k),bool),"same":same,"strong":same&plus["high"],
           "stable":same&plus["conserved"],"stable_high":same&plus["conserved"]&plus["high"]}
    cuts={"none":np.zeros(len(drops),bool)}
    for kind,eligible in (("all",np.ones(len(drops),bool)),("inside",~minus["veto"]),("split",minus["veto"])):
        cuts[kind]=eligible
        cuts[kind+"_low"]=eligible&~minus["high"]
        cuts[kind+"_both"]=eligible&~minus["conserved"]
        cuts[kind+"_uncertain"]=eligible&~minus["conserved"]&~minus["high"]
    for gain,accept in gains.items():
        for policy,veto in cuts.items():
            if policy==gain=="none":
                continue
            yield gain+"__"+policy,k[accept],drops[veto]


def screen(d,dest,clock):
    with timed(clock,"data"):
        control=cache(d,"R033c","control")
        before=[Outcome(r,pairs=control["keys"]) for r in d.refs]
        rows=[]
        midpoint=cache(d,"R033c","midpoint")
    for label,other in (("midpoint","min_variance"),("min_variance","midpoint"),
                        ("species_midpoint","midpoint")):
        external=midpoint if other=="midpoint" else cache(d,"R033c",other)
        root=midpoint if label=="midpoint" else cache(d,"R033c",label)
        with timed(clock,label):
            extra=shifts(root,control,d.n,external)
            lost=shifts(control,root,d.n,external)
            for k,v in (("extra",extra),("lost",lost)):
                np.savez(dest/(label+"_"+k+".npz"),**v)
            for j,(policy,new,drop) in enumerate(rules(extra,lost)):
                w,c=time.monotonic(),time.process_time()
                values=[]
                for r,base in zip(d.refs,before):
                    after=addition(r,remove(r,base,drop),new)
                    diff=after.change(base)
                    values.append((diff["added_tp"],diff["added_fp"],diff["lost_tp"],diff["removed_fp"]))
                    if j==13:
                        check=Outcome(r,pairs=np.union1d(np.setdiff1d(control["keys"],drop),new))
                        assert check.fp==after.fp and np.array_equal(check.pred,after.pred)
                    rows.append(dict(experiment=label+":"+policy,mode="phy",endpoint=r.name,
                               **after.summary,**diff,removed=len(drop),added=len(new),
                               wall_s=time.monotonic()-w,cpu_s=time.process_time()-c))
                print(label,policy,values,flush=True)
    table(dest/"scores.tsv",rows)
    write(dest/"verified.json",dict(dataset=d.name,job=os.environ["SLURM_JOB_ID"],clock=clock,
          code=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("run")
    args=p.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    clock={}
    with timed(clock,"inputs"):
        d=Dataset("qfo")
    screen(d,dest,clock)
