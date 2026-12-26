"""R378. Does phylogenetic distance competition preserve exposed transfer precision?"""
from collections import defaultdict
import os
import sys
import numpy as np

import copy_quartets as probe
from common import HERE,REC,digest,write,timed
from panel import rows
from partial_review import source
from reference import contains
from report import table
from sim_replay import summary

job = probe.job
METRICS = ("precision","recall","f1")
CONDITIONS = ("turnover","divergent_turnover","both")


def marks(z,extra):
    link = probe.prior.index(extra,z["link"])
    domains = (("any",z["unpaired"]),("external",z["unpaired"]&z["outside"]))
    level = np.maximum(z["anchor"],z["alternative"])
    for method,contrast in (("linear",z["linear"]&z["preference"]),
                          ("product",z["product"]&z["preference"]),
                          ("both",z["consistent"]&z["strict"]),("separated",z["over_both"])):
        for scope,domain in domains:
            for tag,significant in (("strong",level<1.e-4),("moderate",level<.01),("all",level>=0)):
                use = contrast&domain&significant
                ix = link[use]
                tax = z["species"][use]
                low = np.full(len(extra),np.iinfo(np.int64).max,np.int64)
                high = np.full(len(extra),-1,np.int64)
                np.minimum.at(low,ix,tax)
                np.maximum.at(high,ix,tax)
                yield f"{method}:{scope}:{tag}:once",high>=0
                yield f"{method}:{scope}:{tag}:twice",high>low


class Cover:
    """R338 had disjoint one-to-one unions. Disallow any orphaned member."""
    def __init__(self,g,extra):
        self.x,self.y = x,y = np.divmod(extra,len(g))
        a,b = g[x],g[y]
        order,idx = np.unique(np.minimum(a,b).astype(np.int64)*len(g)+np.maximum(a,b),return_inverse=True)
        first,second = np.divmod(order,len(g))
        groups = np.r_[first,second]
        nodes = np.unique(np.r_[x,y])
        if (len(np.unique(groups))!=len(groups) or len(nodes)!=np.bincount(g)[groups].sum()
            or np.any(x>=y) or np.any(np.diff(extra)<=0)):
            raise ValueError("Not a matching with complete coverage")
        self.start,self.end,self.component = first,second,idx
        self.n = len(g)

    def decision(self,flag,local):
        keep = np.ones(len(self.start),bool)
        k = self.component
        if local:
            seen = np.zeros(self.n,bool)
            seen[self.x[~flag]] = seen[self.y[~flag]] = True
            keep[k[~seen[self.x]|~seen[self.y]]] = False
        else:
            keep[k[flag]] = False
        return keep,(~flag)&keep[k]

    def project(self,g,keep):
        parent = np.arange(len(g))
        parent[self.end[keep]] = self.start[keep]
        return parent[g]


def policies(g,extra,evidence):
    cover = Cover(g,extra)
    for channel,z in evidence.items():
        for name,flag in marks(z,extra):
            for suffix,local in (("link",True),("join",False)):
                groups,take = cover.decision(flag,local)
                yield f"{channel}:{name}:{suffix}",cover,groups,take


def evaluate(g,extra,native,truth,evidence):
    baseline = summary(native,truth)
    right = contains(truth,extra)
    memo = {}
    for name,cover,keep,take in policies(g,extra,evidence):
        signature = np.packbits(take).tobytes()
        if signature not in memo:
            tp = int(right[take].sum())
            fp = int(take.sum())-tp
            new = int(tp+baseline["tp"])
            count = len(native)+tp+fp
            memo[signature] = dict(tp=new,fp=count-new,fn=len(truth)-new,added_tp=tp,added_fp=fp,
                    marginal_precision=tp/(tp+fp) if tp+fp else None,
                    precision=new/count if count else 0.,recall=new/len(truth),f1=2*new/(count+len(truth)),
                    joins=int(keep.sum()))
        detail = memo[signature]
        yield dict(experiment=name,**detail,**{"d_"+k:detail[k]-baseline[k] for k in METRICS})


def summarize(all_rows):
    grouped = defaultdict(list)
    for r in all_rows:
        grouped[r["experiment"]].append(r)
    screen,measures = [],[]
    for name,rows_ in grouped.items():
        stages = sorted({x["stage"] for x in rows_})
        seen = {x["seed"] for x in rows_}
        if len({(x["stage"],x["seed"],x["condition"]) for x in rows_})!=60 or len(stages)!=4:
            raise ValueError("Mismatched attempts")
        scores = []
        for stage in stages:
            part = [r for r in rows_ if r["stage"]==stage]
            for c in CONDITIONS:
                subset = [r for r in part if r["condition"]==c or c=="both" and
                          sum(t["seed"]==r["seed"] for t in part)==2]
                if not subset:
                    raise ValueError("Empty arm")
                mean = {k:float(np.mean([r[k] for r in subset])) for m in METRICS for k in (m,"d_"+m)}
                scores.append(dict(experiment=name,stage=stage,condition=c,n=len(subset),
                              added_tp=sum(r["added_tp"] for r in subset),
                              added_fp=sum(r["added_fp"] for r in subset),**mean))
        measures.extend(scores)
        passed = (min(r["d_"+k] for r in scores for k in METRICS)>=0 and
                  min(r["added_tp"] for r in scores if r["condition"]=="both")>0)
        tp,fp = (sum(r["added_"+k] for r in rows_) for k in ("tp","fp"))
        if fp>250 or tp>18929:
            raise ValueError("Extra false or correct predictions")
        screen.append(dict(experiment=name,passed=passed,feasible=passed and not name.startswith("full:"),
              n=len(rows_),seeds=len(seen),added_tp=tp,added_fp=fp,marginal=tp/(tp+fp) if tp+fp else None,
              worst_mean_dp=min(r["d_precision"] for r in scores),declines=sum(r["d_precision"]<0 for r in rows_),
              worst_dp=min(r["d_precision"] for r in rows_),
              **{"mean_d_"+k:np.mean([r["d_"+k] for r in rows_]) for k in METRICS}))
    return measures,screen


def run(dest):
    initial = REC/"results/R377-exposed"
    pin = source(initial)
    if pin["code"]!=digest(probe.__file__) or pin["ranking"]!=digest(probe.prior.__file__):
        raise ValueError("Unmatched evidence")
    dest.mkdir()
    clock,results = {},[]
    for meta,_,g,_,sp,extra,native,target,_,_ in job.census.panels():
        key = f"{meta['stage']}_{meta['condition']}_{meta['seed']}"
        with timed(clock,key):
            values = dict(np.load(initial/(key+".npz")))
            scans = {channel:{k.split("_",1)[1]:v for k,v in values.items() if k.startswith(channel+"_")}
                     for channel in probe.CHANNELS}
            adds,old,truth = (job.encode(p,len(g)) for p in (extra,native,target))
            results.extend(dict(**meta,**v) for v in evaluate(g,adds,old,truth,scans))
    scores,screen = summarize(results)
    if len(screen)!=288:
        raise ValueError("Incomplete screen")
    for name,values in (("scores",scores),("screen",screen),("cases",results)):
        table(dest/(name+".tsv"),values)
    write(dest/"verified.json",dict(dataset="exposed",code=digest(__file__),clock=clock,
          job=os.environ["SLURM_JOB_ID"],inputs=digest(initial/"verified.json"),
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
