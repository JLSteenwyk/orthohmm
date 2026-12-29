"""Independent, serialized transfer stages. Each stage needs reviewed evidence and pinned fits."""
import argparse
from importlib.metadata import version
import os
from pathlib import Path
import re
import shutil

from common import REC,SPEED,digest,read,task_cpus,timed,write
from joint_evidence import base,code,finish,sources,verify
from report import table
import gain_balance as effects
import mixed_confirmation as prior
from mixed_confirmation import validation,score,gates
from mixed_panel import jr


HERE = Path(__file__).resolve().parent


def driver(plan):
    return {**prior.driver(),**plan.driver(),**code(__file__,effects)}


def preceding(plan,stage):
    stages = tuple(plan.KEYS)
    i = stages.index(stage)
    return stages[i-1] if i else None


def review_name(plan,stage):
    return f"{plan.STUDY}-{stage}-review"


def approval(plan,stage,request,receipt,identity):
    previous = preceding(plan,stage)
    directory = plan.SELECTION if previous is None else review_name(plan,previous)
    if (request.get("stage")!=stage or request.get("training")!=plan.TRAINING or
            request.get("digest")!=identity or request.get("readback")!=directory
            or not request.get("review","").strip()):
        raise ValueError("Permission does not identify this study")
    approved = tuple(request.get("approved",()))
    if previous is None:
        eligible = {m for m,r in receipt["choice"].items() if r is not None}
    else:
        rows = receipt["decisions"]
        if (receipt["stage"]!=previous or tuple(receipt["keys"])!=plan.KEYS[previous] or
                len({r["mode"] for r in rows})!=len(rows)):
            raise ValueError("Preceding review incomplete")
        eligible = {r["mode"] for r in rows if r["status"]=="review"}
    if (not approved or len(set(approved))!=len(approved)
            or not set(approved)<=eligible.intersection(("seq","phy"))):
        raise ValueError("Ineligible or repeated mode")
    return approved


def signature(plan,stage):
    return HERE/f"{plan.STUDY}_{stage}_permit.json"


def authorize(plan,stage):
    path = signature(plan,stage)
    if not path.is_file():
        raise ValueError("No transfer approved")
    root = base()
    prev = preceding(plan,stage)
    parent = root/(review_name(plan,prev) if prev else plan.SELECTION)
    proof = verify(parent)
    modes = approval(plan,stage,read(path),proof,digest(parent/"verified.json"))
    if prev is not None:
        granted,settings,prior_source,ack = authorize(plan,prev)
        history_dirs = [root/name for name in verified_names(plan,prev)]
        if (not set(modes)<=set(granted) or proof["driver"]!=driver(plan)
                or proof["source"]!={**prior_source,**sources(history_dirs)}
                or proof["permission"]!=ack or set(granted)!={r["mode"] for r in proof["decisions"]}
                or any(row["policy"]!=settings[row["mode"]][0]["policy"] for row in proof["decisions"])):
            raise ValueError("Changed or expanded transfer")
    pins = read(HERE/f"{plan.STUDY}_lock.json")
    locked = [parent]
    models = {}
    for mode in modes:
        settings,files = plan.load(root,mode)
        expected = sources(files)
        if (expected!=pins[mode] or (prev and any(proof["source"][k]!=v for k,v in expected.items()))):
            raise ValueError("Model pin mismatch")
        for folder in files:
            if folder not in locked:
                locked.append(folder)
        models[mode] = settings
    return modes,models,sources(locked),digest(path)


def verified_names(plan,stage):
    index = HERE/f"{plan.STUDY}_{stage}_attempts.json"
    trials = {k:f"{plan.STUDY}-{k}" for k in plan.KEYS[stage]}
    selected = read(index) if index.exists() else trials
    if (set(selected)!=set(trials) or
            any(not re.fullmatch(re.escape(v)+r"(-attempt([2-9]|[1-9][0-9]+))?",selected[k])
                for k,v in trials.items())):
        raise ValueError("Invalid trial mapping")
    return [selected[k] for k in trials]


def run(plan,key):
    stage = key[0]
    spec = plan.specification(key)
    label = verified_names(plan,stage)[plan.KEYS[stage].index(key)]
    if task_cpus()!=4 or shutil.disk_usage(base()).free<200*1024**3:
        raise ValueError("Invalid allocation or storage")
    modes,models,src,ack = authorize(plan,stage)
    cpus = jr.cli.sim.pin_cores(4)
    builds,initial = jr.identities(),driver(plan)
    dest = base()/label
    dest.mkdir()
    write(dest/"launch.json",dict(job=os.environ["SLURM_JOB_ID"],spec=spec,driver=initial,
           cpus=cpus,permission=ack,modes=modes,source=src,base=digest(SPEED/"head35/panel/freeze.json"),
           recovery=digest(REC/"frozen01.json"),tools={m:digest(shutil.which(m)) for m in ("mafft","FastTree")},
           dependencies={m:version(m) for m in ("dendropy","pyvolve","numpy","scipy","biopython")}))
    (dest/"tmp").mkdir()
    os.environ["TMPDIR"] = str(dest/"tmp")
    clock,arms,effort,visible = {},[],[],{}
    stress = preceding(plan,stage) is None
    with timed(clock,"regenerate"):
        create = prior.plan.reproduce if stress else prior.plan.prior.reproducible
        inputs = create(dest/"panel",spec)
        write(dest/"inputs.json",inputs)
    for m in modes:
        (dest/m).mkdir()
    for i,item in enumerate(inputs):
        view = item["condition"]
        rows = (prior.plan.paired_recovery(dest,item,key,builds,clock) if stress else
                jr.exercise(dest,item,int(key[1:]),i,builds,clock))
        if any(x["status"]!="complete" for x in rows):
            raise ValueError("Incomplete reference")
        table(dest/(view+".tsv"),rows)
        arms.extend(rows)
        for mode in modes:
            name = f"{view}-{mode}-R138"
            cost = {}
            row,visible[name] = plan.forecast(dest/name,dest/mode,key,view,models[mode],2,cost)
            effort.append(row)
            clock.update({mode+":"+k:v for k,v in cost.items()})
    table(dest/"runs.tsv",arms)
    table(dest/"effort.tsv",effort)
    products = {str(f.relative_to(dest)):digest(f) for m in modes for f in (dest/m).glob("*.npz")}
    check = authorize(plan,stage)
    if (check[0]!=modes or check[2:]!=(src,ack) or initial!=driver(plan)
            or builds!=jr.identities() or len(products)!=len(modes)*len(inputs)):
        raise ValueError("Input drift or incomplete products")
    finish(dest,clock,src,initial,permission=ack,products=products,observed=visible,
           modes=modes,spec=spec,history=digest(dest/"panel/history.json"))


def evidence(folder,stress,history,identity):
    if stress:
        case = prior.stress_input(folder)
        yield "stress",case,set(case.owners),None
        return
    inputs = read(folder/"inputs.json")
    if tuple(v["condition"] for v in inputs)!=jr.panel.VIEWS:
        raise ValueError("Incomplete observation conditions")
    genes = {g for loc in history["loci"] for g in loc["tips"]}
    lost,missing = set(history["losses"]),set(history["omissions"])
    shared = genes-lost-missing
    for trial,omit in zip(inputs,(set(),lost,missing,lost|missing),strict=True):
        view = trial["condition"]
        _,truth,files,owners,_ = jr.case_inputs(trial)
        if owners.keys()!=genes-omit or truth["history"]!=identity:
            raise ValueError("Different observation masks")
        case = validation.scores.case_truth(history,trial["truth"],owners)
        arms = validation.audit.read_arms(folder,view,case,files)
        if any(x is None for x in arms.values()):
            raise ValueError("Invalid control")
        yield view,case,shared,arms


def read_history(plan,folder,key,access):
    modes,models,src,ack = access
    seal = verify(folder)
    spec = plan.specification(key)
    history = read(folder/"panel/history.json")
    if (tuple(seal["modes"])!=modes or seal["driver"]!=driver(plan) or seal["source"]!=src
            or seal["permission"]!=ack or seal["spec"]!=spec or history["spec"]!=spec
            or seal["history"]!=digest(folder/"panel/history.json")):
        raise ValueError("Changed trial evidence")
    stress = preceding(plan,key[0]) is None
    for view,case,shared,arms in evidence(folder,stress,history,seal["history"]):
        for m in modes:
            label = f"{view}-{m}-R138"
            original = folder/label
            pred = folder/m/(view+".npz")
            if (prior.plan.apply.logic.inputs(original,m)!=seal["observed"][label] or
                    digest(pred)!=seal["products"][str(pred.relative_to(folder))]):
                raise ValueError("Changed treatment or observed controls")
            result = score.evaluate(pred,original,m,case,shared)
            if arms:
                control = validation.scores.measures(arms[m,"control"][1],case.truth,case.owners)
                result.update({"control_"+k:control[k] for k in ("tp","fp","fn",*gates.RATIOS)})
            yield dict(key=key,view=view,taxa=spec["taxa"],model=spec["model"],scale=spec["rate"],
                       clustered=spec["clustered"],mode=m,policy=models[m][0]["policy"],**result)


def review(plan,stage):
    access = authorize(plan,stage)
    keys = plan.KEYS[stage]
    folders = [base()/label for label in verified_names(plan,stage)]
    initial = driver(plan)
    src = {**access[2],**sources(folders)}
    clock,rows,main,details,bounds,balance,impact = {},[],[],[],[],[],[]
    dest = base()/review_name(plan,stage)
    dest.mkdir()
    for key,folder in zip(keys,folders,strict=True):
        with timed(clock,key):
            rows.extend(read_history(plan,folder,key,access))
    stress = preceding(plan,stage) is None
    for m in access[0]:
        active = [r for r in rows if r["mode"]==m]
        evaluate = prior.stress_summary if stress else validation.review
        summary,strata,ci = evaluate(active,keys)
        plan.additional(stage,active,summary)
        tag = dict(mode=m,policy=access[1][m][0]["policy"])
        main.append(dict(**tag,**summary))
        details.extend(dict(**tag,**r) for r in strata)
        bounds.extend(dict(**tag,**r) for r in ci)
        total,extra = effects.summarize(active,keys,("stress",) if stress else gates.VIEWS)
        balance.append(dict(panel=stage,**tag,**total))
        impact.extend(dict(panel=stage,**tag,**r) for r in extra)
    for name,data in (("review",main),("strata",details),("intervals",bounds),("histories",rows),
                      ("totals",balance),("effects",impact)):
        table(dest/(name+".tsv"),data)
    if (access[3]!=authorize(plan,stage)[3] or initial!=driver(plan)
            or src!=sources([base()/k for k in src])):
        raise ValueError("Changed panel or approval")
    finish(dest,clock,src,initial,stage=stage,keys=keys,decisions=main,permission=access[3])


def execute(plan):
    parser = argparse.ArgumentParser()
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--history",choices=sum(plan.KEYS.values(),()))
    group.add_argument("--review",choices=plan.KEYS)
    args = parser.parse_args()
    if args.review:
        review(plan,args.review)
    else:
        run(plan,args.history)
