"""R420-421. Fixed independent nominations between groups and copy competition within them."""
import os
import sys

import numpy as np
from seq_partners import Input,infer,cache
import seq_pair_score as evaluate
import spaced_bridge as bridge
from common import REC,HERE,timed,write,digest
from family_space import compact
from panel import rows,load
from report import table,baseline_panel
from reference import Dataset
from scores import Outcome,group_stats
from scope import composition
from stress_cli import validate

RULE = "dual_0.75_any"


def dual(g,sp,f):
    use,independent = next((a,b) for k,a,b in bridge.policies(f) if k==RULE)
    if not independent:
        raise ValueError("Missing independent nominations")
    n,_,_,masks = composition(g,sp)
    out,_,added,count = bridge.assemble(f,use,independent,g,n,masks)
    return out,added,count


def stable(before,after,n):
    old = before["keys"]
    proposed = after["keys"]
    a,b = divmod(proposed,n)
    repeated = before["groups"][a]==before["groups"][b]
    if (not np.array_equal(old,proposed[repeated]) or
            not np.array_equal(before["evidence"],after["evidence"][repeated])):
        raise ValueError("Revised pre-existing competition")
    return int((~repeated).sum())


def call(dataset,dest):
    dest.mkdir()
    clock = {}
    with timed(clock,"load"):
        d = Input(dataset)
        g = compact(cache(d,"R135","seq")["groups"])
        f = cache(d,"R186","seq")
    with timed(clock,"assemble"):
        merged,added,_ = dual(g,d.sp,f)
        if group_stats(merged,d.sp)["cross_pairs"]!=group_stats(g,d.sp)["cross_pairs"]+added:
            raise ValueError("Expected independent additions")
    infer(d,merged,dest,clock)


def audit(dest):
    dest.mkdir()
    clock = {}
    all_groups,record,post = {},[],[]
    with timed(clock,"replay"):
        expected = {r["endpoint"]:r for r in rows(HERE/"R186_scores.tsv")
                    if r["mode"]=="seq" and r["experiment"]==RULE}
        for dataset in ("ob","three","qfo"):
            d = Dataset(dataset)
            x = evaluate.read_proposals(d,"R418")
            y = evaluate.read_proposals(d,"R420")
            more = stable(x,y,d.n)
            g = y["groups"]
            counts = group_stats(g,d.sp)
            for r in d.refs:
                prior = Outcome(r,groups=x["groups"])
                result = Outcome(r,groups=g)
                w = expected.pop(r.name)
                fields = dict(**result.summary,**counts)
                if any(float(w[k])!=fields[k] for k in ("tp","fp","fn","precision","recall",
                                         "f1","groups","singletons","cross_pairs","largest")):
                    raise ValueError((dataset,r.name,"Not R186"))
                record.append(dict(source=dataset,endpoint=r.name,**fields,**result.change(prior),
                                   new_competitions=more))
                all_groups[r.name] = result.score
        if expected:
            raise ValueError("Unmatched endpoints")
    with timed(clock,"calls"):
        base = baseline_panel()
        control = evaluate.compose(base,evaluate.CHECKPOINTS["R134-supported"])
        values,post = evaluate.score(d,y,(load(),base,control),all_groups)
        for j in values:
            old, = (r for r in rows(HERE/"R419_scores.tsv") if r["policy"]==j["policy"]
                    and r["endpoint"]==j["endpoint"])
            j["new_veto_tp"] = j["veto_tp"]-int(old["veto_tp"])
            j["new_veto_fp"] = j["veto_fp"]-int(old["veto_fp"])
            if min(j["new_veto_tp"],j["new_veto_fp"])<0:
                raise ValueError("Lost veto")
        table(dest/"groups.tsv",record)
        table(dest/"scores.tsv",values)
        table(dest/"comparison.tsv",post)
    write(dest/"verified.json",dict(dataset="qfo",clock=clock,job=os.environ["SLURM_JOB_ID"],
          code=digest(__file__),policy=RULE,files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    validate()
    if sys.argv[1]=="audit":
        audit(REC/"results"/sys.argv[2])
    else:
        call(sys.argv[1],REC/"results"/sys.argv[2])
