"""R306. Test whole-join withdrawals only; keep pre-existing root and pair decisions."""
import os
import sys
import time
import numpy as np

import copy_mosaic as model
from common import REC,digest,timed,write
from reference import Dataset,contains
from report import table
from screen_bridge import get_hits
from screen_combine import cache
from screen_conflicts import remove
from screen_islands import controls
from scores import Outcome,group_stats,fragmentation


def run(name,dest):
    model.validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"inputs"):
        d = Dataset(name)
        *_,primary,control = controls(d)
        origin = cache(d,"R135","phy")
        g,native = origin["groups"],origin["keys"]
        x,y = np.divmod(native,d.n)
        keys = native[primary[x]!=primary[y]]
        if np.any(g[keys//d.n]!=g[keys%d.n]):
            raise ValueError("Crossing primary calls")
        h = cache(d,"R201","prior")
        leaders = model.trial.rec.evidence.Leaders(*(h[k] for k in ("offset","target","score","runner")))
        old = [Outcome(r,pairs=native) if r.qfo else Outcome(r,groups=g) for r in d.refs]
    with timed(clock,"neighbors"):
        stats,edges = model.diagnose(d.sp,primary,g,keys,leaders,get_hits(d))
        np.savez_compressed(dest/"opposition.npz",keys=keys,**stats)
        np.savez_compressed(dest/"edges.npz",**edges)
        table(dest/"scope.tsv",[dict(channel=t,incident=len(edges[t]),pairs=len(v),shared=int((v==4).sum()),
              different=int((v==3).sum()),single=int(((v==1)|(v==2)).sum()),none=int((v==0).sum()))
              for t,v in stats.items()])
    out = []
    with timed(clock,"audit"):
        for tag,active,drop in model.choices(g,keys,origin["islands"],stats):
            start = time.monotonic(),time.process_time()
            pred = model.project(primary,g,active)
            calls = native[~contains(drop,native)]
            if len(calls)+len(drop)!=len(native) or np.any(pred[calls//d.n]!=pred[calls%d.n]):
                raise ValueError("Unexpected removal")
            cost = dict(wall_s=time.monotonic()-start[0],cpu_s=time.process_time()-start[1])
            metrics = group_stats(pred,d.sp)
            for r,before,baseline in zip(d.refs,old,control["phy"],strict=True):
                result = remove(r,before,drop) if r.qfo else Outcome(r,groups=pred)
                if tag=="U_all_any" and r.qfo:
                    exact = Outcome(r,pairs=calls)
                    if not np.array_equal(result.tp,exact.tp) or result.fp!=exact.fp:
                        raise ValueError("Incorrect negative accounting")
                change = result.change(before)
                if change["added_tp"] or change["added_fp"]:
                    raise ValueError("Not a withdrawal")
                out.append(dict(experiment=tag,mode="phy",endpoint=r.name,**result.summary,
                    **result.change(baseline),**metrics,**fragmentation(r,pred),native=len(calls),
                    **{"vs_selected_"+k:v for k,v in change.items()},removed=len(drop),
                    vetoed=int(active.sum()),**cost))
        table(dest/"scores.tsv",out)
    write(dest/"verified.json",dict(dataset=name,job=os.environ["SLURM_JOB_ID"],clock=clock,
          source=digest(__file__),model=digest(model.__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
