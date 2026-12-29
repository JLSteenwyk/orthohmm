"""J055. Distinguish recent-copy errors and split geometry on D/U alone."""
import argparse
from collections import defaultdict
from statistics import median

import numpy as np

from common import timed, task_cpus
from joint_evidence import base, code, finish, sources, verify
from joint_scores import tab
from report import table
import split_diagnostics as traits
import lineage_choice as choice
from lineage_choice import reg, study, cases, rules
from lineage_project import diagnostic, gate, ex


OUTCOMES = ("edits", "harmful", "added_tp","added_fp","lost_tp","removed_fp",
            "removed_recent","removed_ancestral","removed_unrelated","base_fp","base_fn")
EVIDENCE = ("repeated","frac_shared","span","fraction_range","outside",
            "shared_margin","shared_excess","far_margin","far_excess","bridge")


def paths(root,mode):
    return [*choice.review.paths(root,mode),root/f"J052-{mode}", root/choice.SELECTION]


def driver():
    return {**choice.driver(),**code(__file__, traits)}


def profiles(d, folder, old, audit):
    blocks = gate.assignment.prepare(d,"linked")
    _,group,events = ex.sample(old,d.key,d.view,d.mode)
    detail = {}
    with np.load(ex.filename(folder,d.key,d.view),allow_pickle=False) as f:
        for i,(up,down,agree) in zip(f["blocks"],f["levels"],strict=True):
            row = audit.pop((d.key,d.view,str(i)))
            b = blocks[i]
            if int(row["concur"]=="both") != agree:
                raise ValueError("Concurrence changed")
            info = dict(key=d.key,panel=d.key[0],view=d.view,mode=d.mode,block=int(i),
                        structure=row["structure"],direction=row["direction"],
                        up=int(up),down=int(down),agree=int(agree),retained=int(row["retained"]))
            if down>0:
                info.update(traits.characterize(d,b,group))
            detail[int(i)] = info
    return detail


def label(obs, old, detail):
    d = obs.design
    blocks = gate.assignment.prepare(d,"linked")
    ev,_,events = ex.sample(old,d.key,d.view,d.mode)
    groups,masks = ex.changes.classes(obs,np.zeros(len(events)),events,dict(t=.5,b=0.))
    outcome = groups["decoy"]
    expected = np.load(old/f"{d.key}-{d.view}-counts.npy",allow_pickle=False)
    if len(detail)!=len(ev.blocks):
        raise ValueError("Missing observations")
    output = []
    for i,count in zip(ev.blocks,expected,strict=True):
        r = detail[int(i)]
        idx = blocks[i].index
        summary = {k:int(masks[k][idx].sum()) for k in ex.ACTIONS}
        if not np.array_equal(list(summary.values()),count):
            raise ValueError("Inconsistent pair classifications")
        removed = masks["removed_fp"][idx]
        causes = {"removed_"+level:int(np.sum(outcome[idx][removed]==level))
                  for level in ("recent","ancestral","unrelated")}
        if sum(causes.values())!=summary["removed_fp"]:
            raise ValueError("Inconsistent origin")
        base_fp = summary["removed_fp"]+int(masks["retained_fp"][idx].sum())
        base_fn = summary["added_tp"]+int(masks["missed"][idx].sum())
        output.append(dict(r,edits=1,harmful=int(bool(summary["added_fp"]+summary["lost_tp"])),
                           **summary,**causes,base_fp=base_fp,base_fn=base_fn))
    return output


def aggregate(rows):
    return {k:sum(r[k] for r in rows) for k in OUTCOMES}


def group(rows):
    dimensions = defaultdict(list)
    for r in rows:
        def add(field,level):
            dimensions[r["mode"],r["panel"],field,str(level)].append(r)
        if r["down"]:
            add("eligible_split","all")
            for i,label in enumerate(rules.SPLIT):
                if i and r["down"]>=i:
                    add("supported",label)
            add("retain","J047" if r["retained"] else "abstain")
            add("reproduce","both" if r["agree"] else "single")
            add("truth","harmful" if r["harmful"] else "clean")
            add("shared","each_has_other_taxa" if r["both_unique"] else "nested")
            add("exterior","yes" if r["outside"] else "no")
            for k in ("shared_margin","shared_excess","far_margin","far_excess"):
                add(k,"missing" if r[k] is None else "positive" if r[k]>0 else "nonpositive")
        else:
            add("rest",r["direction"]+"_"+r["structure"]+("_joinable" if r["up"]>=2 else "_withheld"))
    return [dict(mode=m,panel=p,by=f,level=x,**aggregate(y)) for (m,p,f,x),y in sorted(dimensions.items())]


def distributions(rows):
    for panel in "DU":
        for harmful in (0,1):
            part = [r for r in rows if r["down"] and r["panel"]==panel and r["harmful"]==harmful]
            if not part:
                continue
            for k in EVIDENCE:
                z = [r[k] for r in part if r[k] is not None]
                yield dict(mode=part[0]["mode"],panel=panel,harmful=harmful,variable=k,total=len(part),n=len(z),
                           low=min(z) if z else None,median=median(z) if z else None,high=max(z) if z else None)


def validate(rows,prior):
    diagnostics = {("P_R",):lambda r:r["down"] or r["up"]>=2,("none_R",):lambda r:r["down"]>0,
                   ("none_H",):lambda r:r["down"]>=2,("none_W",):lambda r:r["down"]>=3,
                   ("none_Q",):lambda r:r["down"]>=4}
    for key,item in prior.items():
        use = [r for r in rows if r["key"]==key[1] and r["view"]==key[2]]
        if key[:1] in diagnostics:
            use = list(filter(diagnostics[key[:1]],use))
        reg.exact(item,{k:sum(r[k] for r in use) for k in ("edits",*ex.ACTIONS)})


def run(mode):
    if task_cpus()!=1:
        raise ValueError("One CPU per mode")
    root = base()
    files = paths(root,mode)
    src,initial = sources(files),driver()
    receipt = verify(files[-1])
    if (receipt["driver"]!=choice.driver() or receipt["source"]!=sources(choice.paths(root))
            or verify(files[-2])["driver"]!=choice.review.driver()):
        raise ValueError("Changed development study")
    dest = root/f"J055-{mode}"
    dest.mkdir()
    clock,detail,rows = {},{},[]
    with timed(clock,"inputs"):
        folder = study.audit(root,mode)
        prior = ex.lock.decision(root,mode)["policy"]
        route = study.study.routing(root,mode)
        ledger = reg.unique(tab(root/f"J050-{mode}/evidence.tsv"),("key","view","block"))
        verify(files[-3])
    with timed(clock,"signals"):
        for k in cases.KEYS:
            for v in cases.views(k):
                d = cases.design(root,k,v,mode)
                detail[k,v] = profiles(d,folder,route[k][1],ledger)
        table(dest/"features.tsv",[r for trial in detail.values() for r in trial.values() if r["down"]])
    with timed(clock,"evaluate"):
        for k in cases.KEYS:
            for obs in cases.observed(root,k,mode):
                rows.extend(label(obs,route[k][1],detail.pop((k,obs.design.view))))
        names = {prior,"P_R","none_R","none_H","none_W","none_Q"}
        controls = reg.unique((r for r in tab(files[-2]/"R138_histories.tsv") if r["policy"] in names),
                              ("policy","key","view"))
        if len(controls)!=len(names)*40 or detail or ledger:
            raise ValueError("Missing development history")
        validate(rows,controls)
        table(dest/"splits.tsv",[r for r in rows if r["down"]])
        table(dest/"distributions.tsv",list(distributions(rows)))
        table(dest/"summary.tsv",group(rows))
    if src!=sources(files) or initial!=driver():
        raise ValueError("Changed inputs")
    finish(dest,clock,src,initial,mode=mode,proposed=len(rows))


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=cases.MODES)
    run(p.parse_args().mode)
