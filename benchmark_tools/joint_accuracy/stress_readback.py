"""J017. Read the single D treatment on U only after every decision is saved."""
import argparse
from itertools import product
from pathlib import Path
from statistics import mean

from common import digest,read,timed
from joint_evidence import base,code,finish,sources,verify
import joint_gates as gates
from joint_scores import tab
from report import table
import transfer_predict as transfer
import transfer_scores as assess
import stress_runs as trials


KEYS = trials.sh.KEYS
MODES = transfer.REG.MODES
METRICS = ("precision","recall","f1","d_precision","d_recall","d_f1","founder_d_precision",
           "founder_d_recall","founder_d_f1","other_d_precision","other_d_recall","other_d_f1",
           "gene_p","gene_r","gene_f1","d_gene_p","d_gene_r","d_gene_f1","d_coverage")


def decision(rows):
    ci = gates.paired(rows,KEYS,views=("stress",))
    if any(r["scale"]!=trials.sh.design(r["key"])["rate"] for r in rows):
        raise ValueError("Different rate class")
    reasons = []
    rates = []
    for field in ("scale","taxa","model"):
        for val in sorted(set(r[field] for r in rows)):
            sub = [r for r in rows if r[field]==val]
            rates.append(dict(stratum=field,level=val,histories=len(sub),
                          **{k:mean(r[k] for r in sub) for k in METRICS}))
            if field=="scale":
                for k in ("d_precision","d_f1"):
                    if rates[-1][k]<0:
                        reasons.append(f"{k}_rate_{val}")
    metrics = {k:mean(r[k] for r in rows) for k in METRICS}
    for k in ("tp","fp","fn","prior_fp","prior_fn","added_tp","lost_tp","added_fp","removed_fp"):
        metrics[k] = sum(r[k] for r in rows)
    for k in ("d_precision","d_recall"):
        if metrics[k]<=0:
            reasons.append("mean_"+k)
    if metrics["founder_d_precision"]<0:
        reasons.append("founder_precision")
    metrics.update(status="reject" if reasons else "review",reasons=",".join(reasons) or "none")
    return metrics,rates,ci


def check(dest,src,model,mode,key,choice):
    rec = verify(dest)
    if (rec["driver"]!=transfer.driver() or rec["key"]!=key or rec["mode"]!=mode or
            rec["source"]!=sources([src,model]) or rec["choice"]!=choice or
            rec["replay"]!=(key in transfer.REG.DEV)):
        raise ValueError("Changed treatment")
    return rec


def read_one(root,mode,key,choice):
    src = root/f"J016-{key}"
    meta = verify(src)
    spec = trials.sh.design(key)
    if (spec!=meta["spec"] or meta["history"]!=digest(src/"panel/history.json")
            or meta["driver"]!=trials.driver()):
        raise ValueError("Different stress input")
    item, = read(src/"inputs.json")
    _,_,files,owners,_ = trials.jr.case_inputs(item)
    case = trials.reference(item,owners)
    folder = src/f"stress-{mode}-R138"
    if {Path(r["path"]).name:r["sha256"] for r in files}!={p.name:digest(p) for p in (folder/"input").iterdir()}:
        raise ValueError("Different production input")
    product_dir = root/f"J017-predict-{mode}-{key}"
    evidence = check(product_dir,src,root/f"J017-lock-{mode}",mode,key,choice)
    if transfer.logic.inputs(folder,mode)!=evidence["observed"]["stress"]:
        raise ValueError("Changed visible observations")
    measures = assess.evaluate(product_dir/"stress.npz",folder,mode,case,set(owners))
    cost, = tab(product_dir/"effort.tsv")
    return dict(key=key,mode=mode,view="stress",policy=choice["policy"],model=spec["model"],
                scale=spec["rate"],taxa=spec["taxa"],**measures,
                **{k:int(cost[k]) for k in ("nominations","completion","edits","ambiguous")},
                **read(src/"summary.json"))


def paths(root):
    pairs = [root/f"J017-replay-{m}-{k}" for m,k in product(MODES,transfer.REG.DEV)]
    pairs.extend(root/f"J017-predict-{m}-{k}" for m,k in product(MODES,KEYS))
    return pairs+[root/f"J017-lock-{m}" for m in MODES]+[root/f"J016-{k}" for k in KEYS]


def driver():
    return code(__file__,trials,trials.sh,transfer,assess,assess.effects,assess.roots,
                assess.scores,assess.check,gates)


def run(dest):
    root = base()
    products = paths(root)
    source = sources(products)
    before = driver()
    dest.mkdir()
    clock,byseed,summary,strata,intervals = {},[],[],[],[]
    for mode in MODES:
        with timed(clock,mode):
            model = root/f"J017-lock-{mode}"
            choice,_,_ = transfer.frozen.load(model,"J017-selection",mode)
            for key in transfer.REG.DEV:
                path = root/f"J017-replay-{mode}-{key}"
                check(path,root/f"J002-{key}",model,mode,key,choice)
            results = [read_one(root,mode,key,choice) for key in KEYS]
            main,groups,interval = decision(results)
            tag = dict(mode=mode,policy=choice["policy"])
            byseed.extend(results)
            summary.append(dict(**tag,**main))
            strata.extend(dict(**tag,**v) for v in groups)
            intervals.extend(dict(**tag,**v) for v in interval)
    for label,records in (("histories",byseed),("stress",summary),("strata",strata),("intervals",intervals)):
        table(dest/(label+".tsv"),records)
    if before!=driver() or sources(products)!=source:
        raise ValueError("Changed inputs")
    finish(dest,clock,source,before,decisions=summary)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output")
    args = parser.parse_args()
    run(base()/args.output)
