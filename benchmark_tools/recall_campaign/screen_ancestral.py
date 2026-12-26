"""R084-85. Distinguish a duplication below the species root from a speciation."""
import argparse
import os
import time

import numpy as np
import ancestral as a
from common import REC,write,timed,digest
from report import table
from reference import Dataset
from scores import Outcome
from screen_combine import cache
from screen_islands import controls
from screen_bridge import get_hits
from screen_graft import mapping


def run(d,dest,clock,within):
    with timed(clock,"inputs"):
        pre,seq,can,phy,old=controls(d)
        r69=cache(d,"R083","phy")
        g=r69["groups"]
        lca=mapping(d)
        lengths=np.load(REC/f"results/R003-{d.name}/trace.npz")["lengths"]
        baseline=[Outcome(r,pairs=r69["keys"]) if r.qfo else Outcome(r,groups=g) for r in d.refs]
    with timed(clock,"propose"):
        z=a.identify(phy,pre,seq,can,g,d.sp,lca,lengths,get_hits(d),within)
        np.savez(dest/"links.npz",**z)
    rows=[]
    with timed(clock,"evaluate"):
        for p in a.policies():
            t,c=time.monotonic(),time.process_time()
            x,y=a.edges(z,p)
            roots=a.join(x,y,z["size"],p.isolated,p.cap)
            new=roots[g]
            size=np.bincount(new)
            added=int(((size*(size-1)).sum()-(z["size"]*(z["size"]-1)).sum())//2)
            ns=int(np.count_nonzero(roots!=np.arange(len(roots))))
            for r,b,ref in zip(d.refs,old["phy"],baseline):
                after=ref if r.qfo else Outcome(r,groups=new)
                diff=after.change(b)
                delta=after.change(ref)
                if delta["lost_tp"] or delta["removed_fp"]:
                    raise ValueError("Loss of pre-existing calls")
                rows.append(dict(mode="phy",experiment=p.label,endpoint=r.name,**after.summary,**diff,
                   dup_joins=ns,extra_membership=added,dup_tp=delta["added_tp"],dup_fp=delta["added_fp"],
                   gain=delta["delta_f1"],dup_precision=delta["marginal_precision"],
                   wall_s=time.monotonic()-t,cpu_s=time.process_time()-c))
    table(dest/"scores.tsv",rows)
    write(dest/"verified.json",dict(dataset=d.name,job=os.environ["SLURM_JOB_ID"],clock=clock,
          source=digest(__file__),policy=digest(a.__file__),within=within,
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("dataset")
    parser.add_argument("run")
    parser.add_argument("--within",action="store_true")
    args=parser.parse_args()
    dest=REC/f"results/{args.run}"
    dest.mkdir(parents=True)
    clock={}
    with timed(clock,"dataset"):
        d=Dataset(args.dataset)
    run(d,dest,clock,args.within)
