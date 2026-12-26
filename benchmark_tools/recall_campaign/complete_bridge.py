"""R314. Factorial of complete parallel placement and the fixed sparse bridge."""
import os
import sys
import time

import numpy as np
import screen_signed as parent
import parallel_support as graph
import lineage_votes as lv
from orthohmm.recovery_evidence import Leaders
from common import HERE,REC,digest,timed,write
from family_space import compact
from followup import report
from panel import rows
from reference import Dataset
from report import table
from scope import composition
from scores import Outcome,group_stats,fragmentation
from screen_combine import cache
from screen_islands import controls
from stress_cli import validate

COMPONENT = "parallel_5"
PLACEMENT = "v5_0.6_0"
JOIN = parent.JOIN


def components(g,sp,h):
    x,y,gap = graph.bb.backbone(g,sp,h)
    select = next(i for k,i in graph.graphs(g,sp,x,y,gap) if k==COMPONENT)
    return graph.bb.components(len(g),x[select],y[select],gap[select],0.)


def placement(g,sp,h,comp):
    new,num = next((z,n) for label,z,n in lv.plans(g,sp,h,comp) if label==PLACEMENT)
    if len(np.unique(g[new>=len(g)]))!=num or np.any(g[new<len(g)]!=new[new<len(g)]):
        raise ValueError("Not a complete R202 split")
    return new


def integrate(g,split,joined,touched):
    if not np.all(joined[~touched]==g[~touched]) or joined.max()>=len(g):
        raise ValueError("Invalid join")
    cut = split>=len(g)
    for selected in (cut,touched):
        whole = np.zeros(int(g.max())+1,bool)
        whole[g[selected]] = True
        if not np.array_equal(whole[g],selected):
            raise ValueError("Partial intervention")
    use = cut&~touched
    projected = np.where(use,split,joined)
    if len(np.unique(projected[use]))!=len(np.unique(split[use])):
        raise ValueError("Placement collided")
    return projected,dict(splits=len(np.unique(g[use])),blocked=len(np.unique(g[cut&touched])),
                          moved=int(use.sum()))


def factorial(g,sp,h,features,comp):
    split = placement(g,sp,h,comp)
    n,_,_,masks = composition(g,sp)
    use,veto = next((a,b) for k,a,b in parent.bridge.policies(features) if k==JOIN)
    joined,changed,extra,count = parent.bridge.assemble(features,use,veto,g,n,masks)
    for prefix,current,touched,add,joins in (("base",g,np.zeros(len(g),bool),0,0),
                                              ("bridge",joined,changed,extra,count)):
        for label,source in (("unsplit",g),("complete",split)):
            result,stats = integrate(g,source,current,touched)
            yield f"{prefix}_{label}",result,dict(joins=joins,extra_pairs=add,**stats)


def guard(out,data,baseline):
    parent.guard(out,data,baseline)
    expected = {r["endpoint"]:tuple(float(r[k]) for k in ("precision","recall","f1"))
                for r in rows(HERE/"R202_scores.tsv") if r["experiment"]==COMPONENT+"_"+PLACEMENT}
    if expected!=data["base_complete"]:
        raise ValueError("Missing R202 control")
    for row in out:
        label = row["experiment"]
        details = [r for r in rows(HERE/"R314_scores.tsv") if r["experiment"]==label]
        row["split_lost_tp"] = sum(int(r["split_lost_tp"]) for r in details)
        row["advance"] &= label=="bridge_complete" and row["split_lost_tp"]==0


def run(dataset,dest):
    validate()
    dest.mkdir()
    clock = {}
    with timed(clock,"input"):
        d = Dataset(dataset)
        g = compact(cache(d,"R135","seq")["groups"])
        base = [Outcome(r,groups=g) for r in d.refs]
        old = controls(d)[-1]["seq"]
        evidence = cache(d,"R186","seq")
        fields = cache(d,"R201","prior")
        h = Leaders(*(fields[k] for k in ("offset","target","score","runner")))
        comp = cache(d,"R201",COMPONENT)["components"]
        if not np.array_equal(g,fields["groups"]) or not np.array_equal(comp,components(g,d.sp,h)):
            raise ValueError("Missing R201 agreement")
    output = []
    with timed(clock,"evaluate"):
        start = time.monotonic(),time.process_time()
        for tag,labels,stats in factorial(g,d.sp,h,evidence,comp):
            elapsed = dict(wall_s=time.monotonic()-start[0],cpu_s=time.process_time()-start[1])
            counts = group_stats(labels,d.sp)
            if tag.endswith("unsplit"):
                uncut = [Outcome(r,groups=labels) for r in d.refs]
            for r,control,b,prior in zip(d.refs,old,base,uncut,strict=True):
                result = Outcome(r,groups=labels)
                marginal = result.change(prior)
                if marginal["added_tp"] or marginal["added_fp"]:
                    raise ValueError("Extra calls after partitioning")
                output.append(dict(experiment=tag,mode="seq",endpoint=r.name,**result.summary,
                              **result.change(control),**counts,**fragmentation(r,labels),**stats,
                              native=counts["cross_pairs"],**{"vs_selected_"+k:v for k,v in result.change(b).items()},
                              **{"split_"+k:v for k,v in marginal.items()},**elapsed))
            start = time.monotonic(),time.process_time()
    table(dest/"scores.tsv",output)
    write(dest/"verified.json",dict(dataset=dataset,job=os.environ["SLURM_JOB_ID"],clock=clock,
          files={"scores.tsv":digest(dest/"scores.tsv")},source=digest(__file__),
          dependencies={p:digest(HERE/p) for p in ("lineage_votes.py","parallel_support.py",
                                                "backbone.py","spaced_bridge.py","screen_signed.py")}))


if __name__=="__main__":
    if sys.argv[1]=="report":
        report("R314",["ob","three","qfo"],mode="seq",guard=guard)
    else:
        run(sys.argv[1],REC/"results"/sys.argv[2])
