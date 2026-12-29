"""Independent paired V or H review for a preauthorized treatment only."""
import argparse
from statistics import mean

from common import digest,timed
import held_control as controls
import joint_audit as audit
from joint_evidence import base,code,finish,sources,verify
import joint_gates as gates
import joint_scores as scores
from report import table
import transfer_scores as assess


def review(rows,keys):
    ci = gates.paired(rows,keys)
    metrics = {k:mean(r[k] for r in rows) for k in
            (*gates.RATIOS,*gates.DELTAS,"gene_p","gene_r","gene_f1","d_gene_p","d_gene_r","d_gene_f1",
             "control_precision","control_recall","control_f1","d_coverage",
             "prior_precision","prior_recall","prior_f1")}
    for k in ("added_tp","added_fp","removed_fp","lost_tp","fp_ancestral","fp_recent","fp_unrelated",
              "tp","fp","fn","prior_fp","prior_fn"):
        metrics[k] = sum(r[k] for r in rows)
    strata = []
    for field in ("view","taxa","scale","clustered"):
        for group in sorted({r[field] for r in rows}):
            items = [r for r in rows if r[field]==group]
            strata.append(dict(stratum=field,level=group,histories=len({r["key"] for r in items}),
                    **gates.summary(items),**{k:mean(r[k] for r in items) for k in
                    ("d_gene_p","d_gene_r","d_gene_f1","control_precision","control_recall","control_f1")}))
    failures = []
    for k in ("precision","recall"):
        if metrics["d_"+k]<=0:
            failures.append("mean_"+k)
    if metrics["founder_d_precision"]<0.:
        failures.append("founder_precision")
    for row in strata:
        if row["stratum"]=="view":
            for k in ("precision","f1"):
                if row["d_"+k]<0:
                    failures.append(row["level"]+"_"+k)
    summary = dict(**metrics,status="reject" if failures else "review",reasons=",".join(failures) or "none")
    return summary,strata,ci


def read_history(path,key,access):
    modes,models,source,permit = access
    seal = verify(path)
    if (tuple(seal["modes"])!=modes or seal["driver"]!=controls.driver() or seal["source"]!=source
            or seal["permission"]!=permit or seal["spec"]["key"]!=key):
        raise ValueError("Unexpected or changed frozen intervention")
    for observed,item,inputs,case,common,history in audit.input_audit(path):
        v = item["condition"]
        spec = history["spec"]
        if observed!=key:
            raise ValueError("Different history")
        original = audit.read_arms(path,v,case,inputs)
        if any(not product for product in original.values()):
            raise ValueError("Unavailable reference")
        for m in modes:
            name = f"{v}-{m}-R138"
            folder = path/name
            pred = path/m/(v+".npz")
            if (controls.transfer.logic.inputs(folder,m)!=seal["observed"][name] or
                    digest(pred)!=seal["products"][str(pred.relative_to(path))]):
                raise ValueError("Changed prediction")
            baseline = scores.measures(original[m,"control"][1],case.truth,case.owners)
            result = assess.evaluate(pred,folder,m,case,common)
            yield dict(key=key,view=v,taxa=spec["taxa"],scale=spec["rate"],clustered=spec["clustered"],
                      mode=m,policy=models[m][0]["policy"],**result,
                      **{"control_"+k:baseline[k] for k in ("tp","fp","fn",*gates.RATIOS)})


def driver():
    return code(__file__,controls,audit,assess,assess.effects,assess.check,assess.roots,gates,scores)


def run(dest,stage):
    root = base()
    access = controls.authorize(stage)
    modes = access[0]
    keys = controls.KEYS[stage]
    inputs = [root/f"{controls.TITLES[stage]}-{k}" for k in keys]
    source = {**sources(inputs),**access[2]}
    before = driver()
    dest.mkdir()
    clock,histories,summary,strata,intervals = {},[],[],[],[]
    for path,key in zip(inputs,keys,strict=True):
        with timed(clock,key):
            histories.extend(read_history(path,key,access))
    for mode in modes:
        rows = [r for r in histories if r["mode"]==mode]
        main,parts,bounds = review(rows,keys)
        tag = dict(mode=mode,policy=access[1][mode][0]["policy"])
        summary.append(dict(**tag,**main))
        strata.extend(dict(**tag,**r) for r in parts)
        intervals.extend(dict(**tag,**r) for r in bounds)
    for name,records in (("review",summary),("strata",strata),("intervals",intervals),("histories",histories)):
        table(dest/(name+".tsv"),records)
    if (before!=driver() or source!=sources([root/k for k in source])
            or access[3]!=controls.authorize(stage)[3]):
        raise ValueError("Input drift")
    finish(dest,clock,source,before,stage=stage,keys=keys,decisions=summary,permission=access[3])


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output")
    parser.add_argument("stage",choices=controls.TITLES)
    args = parser.parse_args()
    run(base()/args.output,args.stage)
