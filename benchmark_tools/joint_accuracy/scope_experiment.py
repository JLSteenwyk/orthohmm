"""Compare subsets of held J039 whole-scope edits to R138 and J047 on D/U."""
from collections import defaultdict
from statistics import mean

import numpy as np

from common import timed
from joint_evidence import code
from joint_scores import tab
from report import table
import lineage_choice as earlier
from lineage_choice import study, review, reg, prior
from lineage_project import ex, cases, gate


def driver():
    return {**earlier.driver(), **code(__file__)}


def records(root,folder,mode,meta):
    refs = {"R138",meta["plan"]["policy"],meta["prior"]["policy"]}
    return dict(ledger=reg.unique(tab(folder/"decisions.tsv"), ("key","view","policy")),
                old=reg.unique((r for r in tab(root/f"J047-{mode}/R138_histories.tsv")
                                 if r["policy"] in refs),("policy","key","view")))


def ancestry(d, route, plan, reference, root):
    (first,second),training,_ = route
    stage = ex.selected.app.method(plan)
    scores = {key:ex.nest.read(ex.mix.score_file(folder,d.key,d.view,key),len(d.called))
              for key,folder in (("profile",first),(stage,second))}
    p = ex.project.method_scores(scores,plan["method"],len(d.called))
    ev,group,events = ex.sample(training,d.key,d.view,d.mode)
    with np.load(ex.filename(root/f"J046-{d.mode}",d.key,d.view),allow_pickle=False) as f:
        i, = np.flatnonzero(f["names"]==reference["policy"])
        old = f["groups"][i],f["events"][i]
        prior = f["accept"][i]
    labels = np.load(training/f"{d.key}-{d.view}-counts.npy",allow_pickle=False)
    return ev, group, events, old, prior, labels, p, scores["profile"], scores[stage]


def evaluate(root, obs, folder, route, meta, books, independent):
    d = obs.design
    k,v = d.key,d.view
    plan,reference = meta["plan"],meta["prior"]
    ev,group,events,old,retained,labels,p,a,b = ancestry(d,route,plan,reference,root)
    weights = gate.assignment.opt.affinity(p,d.called,plan["t"],plan["b"])
    def gain(e):
        call = np.where(e==-2,d.called,e>=0)
        return (int(weights[call].sum())-int(weights[d.called].sum()))/gate.assignment.opt.SCALE
    blocks = gate.assignment.prepare(d,"linked")
    refs = {field:plan[field] for field in ("method","scope","t","b")}
    results = {plan["policy"]:(group,events),reference["policy"]:old}
    profiles = {name:dict(key=k,view=v,mode=d.mode,**refs,replaced=int(n),gain=gain(e))
                for (name,(_,e)),n in zip(results.items(),(len(ev.blocks),retained.sum()),strict=True)}
    with np.load(ex.filename(folder,k,v),allow_pickle=False) as f:
        spec = list(meta["rules"])
        accepted,groups,codes = f["accept"],f["groups"],f["events"]
        if (spec!=f["names"].tolist() or not np.array_equal(f["blocks"],ev.blocks)
                or accepted.shape!=(len(spec),len(ev.blocks)) or accepted.dtype!=bool
                or groups.shape!=(len(spec),len(d.group)) or codes.shape!=(len(spec),len(d.called))):
            raise ValueError("Different or incomplete proposals")
        detail = independent(d,blocks,ev,group,events,a,b,retained,f,meta,books,accepted)
    comparisons = {}
    for i,name in enumerate(spec):
        take = accepted[i]
        g, e = d.group.copy(),np.full_like(events,-2)
        for block in ev.blocks[take]:
            z = blocks[block]
            g[z.members],e[z.index] = group[z.members],events[z.index]
        if not np.array_equal(g,groups[i]) or not np.array_equal(e,codes[i]):
            raise ValueError("Partial or changed revision")
        results[name] = g,e
        tag = books["ledger"].pop((k,v,name))
        comparisons[name] = (labels[take].sum(0), labels[take & ~retained].sum(0)
                             + labels[~take & retained].sum(0)[[2,3,0,1]])
        reg.exact(tag,dict(initial=len(take),replaced=int(take.sum()),changed=int(comparisons[name][0].sum()),
                           gain=gain(e),**detail[name]))
        profiles[name] = tag
    policies = dict(R138=dict(method="none",b=0.,t=.5),**dict.fromkeys(results,plan))
    values = list(prior.review.earlier.evaluate(obs,policies,results,profiles,{plan["method"]:p}))
    for row in values[:3]:
        original = books["old"].pop((row["policy"],k,v))
        if any(str(value)!=original[field] for field,value in row.items()):
            raise ValueError("Reference drift")
    def calls(e):
        return np.where(e==-2,d.called,e>=0)
    before = calls(old[1])
    truth = ex.changes.member(d.code(),obs.truth)
    groups, masks = ex.changes.classes(obs,p,events,plan)
    outcome = groups["decoy"]
    changes = np.column_stack([np.array([int(np.sum(masks[action][blocks[i].index]
                          & (outcome[blocks[i].index]==origin))) for i in ev.blocks],dtype=int)
                          for action in ("added_fp","removed_fp") for origin in ("ancestral","recent","unrelated")])
    if not np.array_equal(changes.reshape(len(ev.blocks),2,3).sum(2),labels[:,[1,3]]):
        raise ValueError("Error categories incomplete")
    paired, causes = [],[]
    for i,row in enumerate(values[3:]):
        name = row["policy"]
        diff = prior.review.delta(row,values[2],calls(results[name][1]),before,truth)
        for outcome,count in zip((row,diff),comparisons[name],strict=True):
            if any(outcome[c]!=v for c,v in zip(ex.ACTIONS,count,strict=True)):
                raise ValueError("Inconsistent intervention counts")
        paired.append(diff)
        columns = ("add_ancient","add_recent","add_unrelated","remove_ancient","remove_recent","remove_unrelated")
        causes.append(dict(mode=d.mode,key=k,view=v,policy=name,
                           **dict(zip(columns,changes[accepted[i]].sum(0).tolist(),strict=True))))
    return values,paired,causes


def assess(root, dest, folder, mode, meta, books, check, clock):
    routes = study.study.routing(root,mode)
    direct,relative,causes = defaultdict(list),defaultdict(list),[]
    for k in cases.KEYS:
        with timed(clock,k):
            for obs in cases.observed(root,k,mode):
                main,diff,groups = evaluate(root,obs,folder,routes[k],meta,books,check)
                for batch,items in ((direct,main),(relative,diff)):
                    for r in items:
                        batch[r["policy"]].append(r)
                causes.extend(groups)
    if any(books.values()):
        raise ValueError("Unpaired inputs")
    with timed(clock,"aggregate"):
        table(dest/"causes.tsv",causes)
        scores = review.summarize(mode,dest,direct,True)
        contrast = review.summarize(mode,dest,relative,False)
    return scores,contrast


def decoded(folder, mode, meta, controls, decisions):
    """Read the saved counts back with a separately checked set of denominators."""
    audit = earlier.audit
    names = ("R138",meta["plan"]["policy"],meta["prior"]["policy"])
    grid = meta["rules"]
    expected = len(grid)*len(audit.WINDOWS)
    raw,changes = [reg.unique(tab(folder/f"{source}_histories.tsv"), ("policy","key","view"))
                   for source in ("R138","J047")]
    if (len(raw)!=expected+3*len(audit.WINDOWS) or len(changes)!=expected or len(decisions)!=expected):
        raise ValueError("Incomplete comparison")
    data = {("R138","decoded"):{},("J047","decoded"):{}}
    out = {}
    for name in (*names,*grid):
        data["R138","decoded"][name] = [
            dict(audit.decode(raw[name,k,v],mode,controls,raw["R138",k,v]),policy=name)
            for k,v in audit.WINDOWS]
        counts = []
        if name in grid:
            data["J047","decoded"][name] = [
                dict(prior.compare(raw[name,k,v],raw[names[-1],k,v],changes[name,k,v]),policy=name)
                for k,v in audit.WINDOWS]
            counts = [decisions[name,k,v] for k,v in audit.WINDOWS]
        row = earlier.measures(folder,mode,data,name,grid,counts)
        for label,keys in review.PANELS.items():
            selected = [r for r in data["J047","decoded"].get(name,()) if r["key"] in keys]
            if selected:
                difference = sum(r["added_tp"]+r["removed_fp"]-r["added_fp"]-r["lost_tp"] for r in selected)
                before = sum(int(raw[names[-1],k,v]["fp"])+int(raw[names[-1],k,v]["fn"])
                             for k,v in audit.WINDOWS if k in keys)
                row[label+"_vs_J047_errors"] = difference/before
            else:
                row[label+"_vs_J047_errors"] = "NA"
            for field in ("d_gene_p","d_gene_r"):
                row[label+"_vs_J047_"+field] = (mean(r[field] for r in selected) if selected else "NA")
        out[name] = row
    if any(remaining for (_,kind),remaining in data.items() if kind!="decoded"):
        raise ValueError("Unexpected comparisons")
    for row in out.values():
        row["pareto"] = prior.pareto(row,list(out.values()))
    return out
