"""R450: set-level re-score of exposed simulations and paired seed contrasts."""
from collections import Counter,defaultdict
import os
import sys

import numpy as np

import contrast_standard as stage
from common import REC,WORKING,digest,read,timed,write
from marker_contrast import interval,METRICS
from panel import rows
from partial_review import source
from report import table


def calls(keys,names,sp,groups=None):
    pairs = set()
    n = len(names)
    for k in keys:
        x,y = divmod(int(k),n)
        if (not 0<=x<y<n or sp[x]==sp[y] or (groups is not None and groups[x]!=groups[y])):
            raise ValueError("Non-native pair")
        pairs.add(tuple(sorted((names[x],names[y]))))
    if len(pairs)!=len(keys):
        raise ValueError("Duplicate")
    return pairs


def score(pairs,truth):
    tp = len(pairs & truth)
    return dict(tp=tp,fp=len(pairs-truth),fn=len(truth-pairs),precision=tp/len(pairs) if pairs else 0.,
                recall=tp/len(truth),f1=2*tp/(len(pairs)+len(truth)))


def contrasts(stage_name,condition,attempted,group,rng):
    if not group or len(set(r["seed"] for r in group))!=len(group) or len(group)>attempted:
        raise ValueError("Insufficient or duplicate results")
    intervals = []
    for k in METRICS:
        v = interval([r["d_"+k] for r in group],rng)
        intervals.append(dict(stage=stage_name,condition=condition,metric=k,**v))
    qualified = all(r["mean"]>=0 for r in intervals) and all(r["d_f1"]>=-.005 for r in group)
    card = dict(stage=stage_name,condition=condition,attempted=attempted,complete=len(group),
                active=sum(r["d_tp"]+r["d_fp"]>0 for r in group),eligible=qualified,
                d_tp=sum(r["d_tp"] for r in group),d_fp=sum(r["d_fp"] for r in group),
                **{"d_"+r["metric"]:r["mean"] for r in intervals})
    return card,intervals


def validate(path):
    stats = list(rows(path/"attempts.tsv"))
    data = list(rows(path/"scores.tsv"))
    expected = stage.expected_cases()
    checked = []
    for label,folder,row in stage.trial.sim_cases():
        if label not in ("dev","validation"):
            raise ValueError("Do not access new seeds")
        seed = int(row["seed"])
        key = (label,row["condition"],seed)
        case,truth,_,owners,_ = stage.trial.case_inputs(row,label)
        a = stats.pop(0)
        status = read(folder/case/"phy.json")
        if ((a["stage"],a["condition"],int(a["seed"]))!=key or a["case"]!=case or
                a["status"]!=status["status"] or a["reason"]!=(status["reason"] or "NA")):
            raise ValueError("Different status")
        file = path/(label+"_"+case+".npz")
        if key not in expected:
            if a["status"]!="no_connected_markers" or file.exists():
                raise ValueError("Invalid failure")
            continue
        names = [(folder/case/m/"out"/WORKING/"high_sensitivity_checkpoint"/"gene_names.txt")
                 .read_text().splitlines() for m in ("seq","phy")]
        if names[0]!=names[1] or set(names[0])!=set(owners) or len(names[0])!=len(owners):
            raise ValueError("Gene order changed")
        actual = {tuple(sorted(pair)) for pair in truth["ortholog_pairs"]}
        with np.load(file) as z:
            original = calls(z["native"],names[0],z["sp"])
            additional = calls(z["extra"],names[0],z["sp"],z["groups"])
        if original&additional or len(additional)!=int(a["used_b"]) or len(actual)!=len(truth["ortholog_pairs"]):
            raise ValueError("Unaccounted decision")
        base = score(original,actual)
        if tuple(base[k] for k in ("tp","fp","fn"))!=expected.pop(key):
            raise ValueError("Different R133")
        out = score(original|additional,actual)
        result = dict(stage=label,condition=row["condition"],seed=seed,case=case,**out,
                      **{"d_"+k:v-base[k] for k,v in out.items()})
        if {k:str(v) for k,v in result.items()}!=data.pop(0):
            raise ValueError("Disagreement")
        checked.append(result)
    if expected or stats or data or len(checked)!=98:
        raise ValueError("Missing cases")
    return checked


def run(dest,sha):
    base = REC/"results/R449-standard"
    proof = source(base,sha)
    if proof["code"]!=digest(stage.__file__) or proof["lock"]!=stage.proposal.lock():
        raise ValueError("Incorrect protocol")
    dest.mkdir()
    clock = {}
    with timed(clock,"audit"):
        checked = validate(base)
    rng = np.random.default_rng(61125)
    by = defaultdict(list)
    for row in checked:
        by[row["stage"],row["condition"]].append(row)
    attempts = Counter((r["stage"],r["condition"]) for r in rows(base/"attempts.tsv"))
    if (set(attempts)!=set(by) or len(by)!=14 or
            Counter((stage_name,n) for (stage_name,_),n in attempts.items())!={("dev",10):7,("validation",5):7}):
        raise ValueError("Incomplete study")
    with timed(clock,"resample"):
        gates,intervals = [],[]
        for (label,condition),group in sorted(by.items()):
            card,boot = contrasts(label,condition,attempts[label,condition],group,rng)
            gates.append(card)
            intervals.extend(boot)
    for title,report in (("scores",checked),("gates",gates),("intervals",intervals)):
        table(dest/(title+".tsv"),report)
    write(dest/"verified.json",dict(dataset="standard",code=digest(__file__),job=os.environ["SLURM_JOB_ID"],
          clock=clock,source=sha,lock=proof["lock"],files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1],sys.argv[2])
