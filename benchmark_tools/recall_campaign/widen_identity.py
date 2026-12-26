"""R473. Recompute the locked Seq projection; distinguish metric ties and identical calls."""
import os
import sys

import numpy as np
import widen_transfer as tr
from common import HERE,REC,digest,timed,write
from panel import rows
from report import table
from scores import Outcome,paired
from screen_combine import cache


def run(name,dest):
    seal = tr.lock()
    dest.mkdir()
    clock = {}
    with timed(clock,"inputs"):
        d = tr.study.prior.Dataset(name)
        g = tr.sim.compact(cache(d,"R135","seq")["groups"])
        f = cache(d,"R186","seq")
        scores = cache(d,"R469","evidence")
        h = tr.study.data(d)
        target = {(r["experiment"],r["endpoint"]):r for r in rows(HERE/"R470_scores.tsv") if r["mode"]=="seq"}
    extras,predictions,blocks = [],[],{}
    summaries,intervals = [],[]
    for band in (64,192):
        label = tr.CHOICE.replace("192",str(band))
        with timed(clock,"infer"+str(band)):
            features = tr.model.extract(g,d.sp,f,h,scores,band)
            earlier = cache(d,"R470","seq"+str(band))
            if set(earlier)!=set(features) or any(not np.array_equal(earlier[k],v) for k,v in features.items()):
                raise ValueError("Changed competition evidence")
            new,changed,n,joins = tr.select(g,d.sp,f,features)
            extra = np.sort(tr.trial.extra_pairs(len(g),g,new,d.sp,np.flatnonzero(changed)))
            if len(extra)!=n or np.any(np.diff(extra)<=0):
                raise ValueError("Wrong join set")
            blocks["band"+str(band)] = new
            extras.append(extra)
        with timed(clock,"score"+str(band)):
            panel = {}
            for r in d.refs:
                result = Outcome(r,groups=new)
                base = Outcome(r,groups=g)
                current = target[label,r.name]
                if (any(float(current[k])!=v for k,v in result.summary.items() if v is not None) or
                        n!=int(current["extra_pairs"]) or joins!=int(current["joins"])):
                    raise ValueError("Different prediction")
                panel[r.name] = result
                summaries.append(dict(band=band,endpoint=r.name,joins=joins,added=n,
                            **result.summary,**result.change(base)))
                ci = paired(r,base,result)
                for j,k in enumerate(("precision","recall","f1")):
                    intervals.append(dict(band=band,endpoint=r.name,metric=k,
                           delta=result.score[j]-base.score[j],low=ci[0][j] if ci else None,
                           high=ci[1][j] if ci else None))
            predictions.append(panel)
    first,second = predictions
    common = len(np.intersect1d(*extras,assume_unique=True))
    audit = []
    for r in d.refs:
        a,b = first[r.name],second[r.name]
        audit.append(dict(endpoint=r.name,shared=common,only64=len(extras[0])-common,
              only192=len(extras[1])-common,tp_changed=int((a.tp^b.tp).sum()),fp_changed=len(a.fp^b.fp)))
    table(dest/"agreement.tsv",audit)
    table(dest/"scores.tsv",summaries)
    table(dest/"intervals.tsv",intervals)
    np.savez_compressed(dest/"partitions.npz",**blocks)
    write(dest/"verified.json",dict(dataset=name,job=os.environ["SLURM_JOB_ID"],clock=clock,
          lock=seal,source=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1],REC/"results"/sys.argv[2])
