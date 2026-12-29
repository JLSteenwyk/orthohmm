"""J025-J027. Independent checks only after every new history has been sealed."""
import argparse
from statistics import mean

from common import digest,read,timed
import mixed_panel as plan
from joint_evidence import base,code,finish,sources,verify
import held_review as validation
import joint_gates as gates
from joint_scores import tab
from report import table
import transfer_scores as score


def driver():
    return {**plan.driver(),**validation.driver(),**code(__file__)}


def stress_summary(rows,keys):
    ci = gates.paired(rows,keys,views=("stress",))
    items = ("gene_p","gene_r","gene_f1","d_gene_p","d_gene_r","d_gene_f1","d_coverage",
              "prior_precision","prior_recall","prior_f1")
    def stats(data):
        return dict(**gates.summary(data),**{k:mean(r[k] for r in data) for k in items})
    summary = stats(rows)
    for k in ("added_tp","added_fp","removed_fp","lost_tp","fp_ancestral","fp_recent","fp_unrelated",
              "tp","fp","fn","prior_fp","prior_fn"):
        summary[k] = sum(r[k] for r in rows)
    issues = []
    for k in ("d_precision","d_recall"):
        if summary[k]<=0:
            issues.append(k)
    for k in ("founder_d_precision","d_gene_p"):
        if summary[k]<0:
            issues.append(k)
    strata = []
    for by in ("scale","taxa","model"):
        groups = sorted({r[by] for r in rows})
        if len(groups)!=2:
            raise ValueError("Incomplete stress design")
        for g in groups:
            group = [r for r in rows if r[by]==g]
            detail = stats(group)
            strata.append(dict(stratum=by,level=g,histories=len(group),**detail))
            if by=="scale":
                for k,floor in (("d_precision",0.),("d_f1",0.),("d_recall",-.002)):
                    if detail[k]<floor:
                        issues.append(f"{k}_rate_{g}")
    summary.update(status="reject" if issues else "review",reasons=",".join(issues) or "none")
    return summary,strata,ci


def stress_input(folder):
    item, = read(folder/"inputs.json")
    _,_,files,owners,_ = plan.jr.case_inputs(item)
    case = plan.stress.reference(item,owners)
    if item["condition"]!="stress" or plan.stress.summarize(item,case)!=read(folder/"summary.json"):
        raise ValueError("Different T input")
    records = list(tab(folder/"stress.tsv"))
    expected = {r["path"].split("/")[-1]:r["sha256"] for r in files}
    if (len(records)!=2 or {r["mode"] for r in records}!=set(plan.lock.cases.MODES)
            or records[0]["hit_key"]!=records[1]["hit_key"]):
        raise ValueError("Unpaired control")
    for row in records:
        path = folder/f'stress-{row["mode"]}-R138'
        if (row["arm"]!="R138" or row["receipt"]!=digest(path/"status.json")
                or row["command"]!=digest(path/"command.json") or row["log"]!=digest(path/"native.log")
                or expected!={p.name:digest(p) for p in (path/"input").iterdir()}):
            raise ValueError("Control receipt changed")
        control = read(path/"status.json")
        plan.stress.verify_trial(path,control,case)
        if any(float(row[k])!=control[k] for k in ("tp","fp","fn","precision","recall","f1")):
            raise ValueError("Different source endpoints")
    return case


def evidence(folder,key):
    if key in plan.KEYS["T"]:
        case = stress_input(folder)
        yield "stress",case,set(case.owners),None
        return
    for observed,item,files,case,common,_ in validation.audit.input_audit(folder):
        view = item["condition"]
        arms = validation.audit.read_arms(folder,view,case,files)
        if observed!=key or any(r is None for r in arms.values()):
            raise ValueError("Invalid control")
        yield view,case,common,arms


def read_history(folder,key,access):
    modes,models,source,permit = access
    seal = verify(folder)
    expected = plan.specification(key)
    if (tuple(seal["modes"])!=modes or seal["driver"]!=plan.driver() or seal["source"]!=source
            or seal["permission"]!=permit or seal["spec"]!=expected
            or seal["history"]!=digest(folder/"panel/history.json")
            or read(folder/"panel/history.json")["spec"]!=expected):
        raise ValueError("Unexpected or changed treatment")
    for v,case,common,arms in evidence(folder,key):
        for m in modes:
            label = f"{v}-{m}-R138"
            src = folder/label
            pred = folder/m/(v+".npz")
            if (plan.apply.logic.inputs(src,m)!=seal["observed"][label] or
                    digest(pred)!=seal["products"][str(pred.relative_to(folder))]):
                raise ValueError("Changed prediction")
            result = score.evaluate(pred,src,m,case,common)
            if arms:
                original = validation.scores.measures(arms[m,"control"][1],case.truth,case.owners)
                result.update({"control_"+k:original[k] for k in ("tp","fp","fn",*gates.RATIOS)})
            yield dict(key=key,view=v,taxa=expected["taxa"],model=expected["model"],
                    scale=expected["rate"],clustered=expected["clustered"],
                    mode=m,policy=models[m][0]["policy"],**result)


def run(dest,stage):
    access = plan.authorize(stage)
    root = base()
    keys = plan.KEYS[stage]
    folders = [root/f"{plan.STAGES[stage]}-{k}" for k in keys]
    initial = driver()
    source = {**sources(folders),**access[2]}
    clock,rows,main,details,bounds = {},[],[],[],[]
    dest.mkdir()
    for key,folder in zip(keys,folders,strict=True):
        with timed(clock,key):
            rows.extend(read_history(folder,key,access))
    for mode in access[0]:
        panel = [r for r in rows if r["mode"]==mode]
        evaluator = stress_summary if stage=="T" else validation.review
        summary,strata,ci = evaluator(panel,keys)
        tag = dict(mode=mode,policy=access[1][mode][0]["policy"])
        main.append(dict(**tag,**summary))
        details.extend(dict(**tag,**r) for r in strata)
        bounds.extend(dict(**tag,**r) for r in ci)
    for name,records in (("review",main),("strata",details),("intervals",bounds),("histories",rows)):
        table(dest/(name+".tsv"),records)
    if (access[3]!=plan.authorize(stage)[3] or initial!=driver()
            or source!=sources([root/k for k in source])):
        raise ValueError("Changed inputs or approval")
    finish(dest,clock,source,initial,stage=stage,keys=keys,decisions=main,permission=access[3])


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("output")
    ap.add_argument("stage",choices=plan.STAGES)
    cfg = ap.parse_args()
    run(base()/cfg.output,cfg.stage)
