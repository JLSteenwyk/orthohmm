"""R241. Relocate or detach whole unsupported components; never sever old native calls."""
import sys
import time
import os

import numpy as np

from atomic_placement import validate
from common import REC,digest,write,timed
from reference import Dataset
from report import table
from scores import Outcome,fragmentation,group_stats
from screen_islands import controls
from screen_combine import cache


def policies(z):
    a=z["gene"]
    size=z["size"][a]
    strong=z["strong"]>=.5*z["matches"]
    supported=z["support"]>=.75*size
    many=z["target_species"]>=3
    empty=z["home"]==0
    rbh=z["mutual"]>0
    for gap in (0.,.25,.5):
        base=(z["gap"]>=gap)&(z["matches"]>=2)&(z["target_species"]>=2)
        for label,rule in (("base",base),("strong",strong&supported),("single",strong&(size==1)),
                         ("cluster",supported&(size>1)),("rbh",rbh),("orphan",empty),
                         ("clean",strong&supported&empty),("many",many),("two",z["mutual"]>=2),
                         ("rare",empty&many&supported),("recover",rbh&strong&supported),
                         ("full",many&strong&rbh&empty&supported)):
            for detach in (False,True):
                yield f"{label}_{gap}_"+("detach" if detach else "move"),base&rule,detach


def place(g,z,flags,detach):
    atom=z["atom"]
    a,b=z["gene"][flags],z["target"][flags]
    weight=z["size"]
    n=len(g)
    if not detach:
        # Drop every proposed addition to a recipient if combined size exceeds the cap.
        budget=np.bincount(b,weights=weight[a],minlength=n)
        approved=z["old_size"][b]+budget[b]<=300
        a,b=a[approved],b[approved]
    core=z["anchor"]
    destination=core[g].copy()
    if np.any(a==destination[a]) or np.any(b==g[a]) or len(np.unique(a))!=len(a):
        raise ValueError("Not an atomic move")
    destination[a]=a if detach else core[b]
    new=destination[atom]
    if np.any(new[new]!=new):
        raise ValueError("Moved an anchor")
    return new,len(a),int(weight[a].sum())


def size_stats(g,new,stats,orig):
    _,counts=np.unique(g.astype(np.int64)*len(g)+new,return_counts=True)
    kept=int((counts*(counts-1)).sum()//2)
    return dict(lost_memberships=orig["all_pairs"]-kept,added_memberships=stats["all_pairs"]-kept)


def run(d,dest):
    validate()
    dest.mkdir()
    clock={}
    with timed(clock,"data"):
        before=controls(d)[-1]["phy"]
        src=cache(d,"R135","phy")
        g,keys=src["groups"],src["keys"]
        z=cache(d,"R240","plan")
        x,y=np.divmod(keys,d.n)
        if not np.array_equal(z["atom"][x],z["atom"][y]) or not np.array_equal(g[z["atom"]],g):
            raise ValueError("Would separate prior native calls")
        base=[Outcome(r,pairs=keys) if r.qfo else Outcome(r,groups=g) for r in d.refs]
        orig=group_stats(g,d.sp)
    with timed(clock,"score"):
        rows=[]
        for name,mask,detach in policies(z):
            t=time.monotonic(),time.process_time()
            new,n,moved=place(g,z,mask,detach)
            cost=dict(wall_s=time.monotonic()-t[0],cpu_s=time.process_time()-t[1])
            if np.any(new[z["atom"]]!=new):
                raise ValueError("A component is no longer intact")
            stats=group_stats(new,d.sp)
            changes=size_stats(g,new,stats,orig)
            if detach and changes["added_memberships"]:
                raise ValueError("Detachment cannot add links")
            for ref,control,old in zip(d.refs,before,base):
                out=old if ref.qfo else Outcome(ref,groups=new)
                rows.append(dict(experiment=name,mode="phy",endpoint=ref.name,**out.summary,
                   **out.change(control),**{"vs_selected_"+k:v for k,v in out.change(old).items()},
                   **stats,**changes,**fragmentation(ref,new),moved_components=n,moved_genes=moved,
                   native=len(keys),**cost))
        table(dest/"scores.tsv",rows)
    write(dest/"verified.json",dict(dataset=d.name,clock=clock,job=os.environ["SLURM_JOB_ID"],
          code=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(Dataset(sys.argv[1]),REC/"results"/sys.argv[2])
