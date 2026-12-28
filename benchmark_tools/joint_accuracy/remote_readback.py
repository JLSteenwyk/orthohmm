"""J015. Verify every event witness and apply the same gates to expanded contexts."""
import argparse
from collections import defaultdict

import numpy as np

from common import timed
from joint_evidence import base,code,finish,sources,verify
from joint_scores import tab
from report import table
from witness_extract import MODES,VIEWS
import witness_cases as folds
import ancestry_readback as judge
import remote_cases as data
import remote_fit as fit
import remote_predict as recipe


def gather(src,obs,profile,scores):
    d = obs.design
    plan = recipe.policies(d.mode)
    with np.load(src/f"{d.key}-{d.view}.npz",allow_pickle=False) as a:
        names,partitions,events = a["names"],a["groups"],a["events"]
        if (set(names)!=set(plan)-{"R138"} or len(set(names))!=len(names) or
                set(profile)!=set(names) or len(partitions)!=len(events) or len(events)!=len(names)):
            raise ValueError("Incomplete projection grid")
        results = dict(zip(names,zip(partitions,events)))
    yield from judge.evaluate(obs,plan,results,profile,scores)


def screen(by_policy,mode):
    spec = recipe.policies(mode)
    if set(spec)!=set(by_policy):
        raise ValueError("Missing intervention")
    records,detail,intervals = [],[],[]
    for key,tag in spec.items():
        rows = by_policy[key]
        summary,strata,ci = judge.gates.screen(rows,folds.DEV)
        for name in ("gene_p","gene_r","gene_f1","d_gene_p","d_gene_r","d_gene_f1","d_mixed","d_fragmented"):
            summary[name] = float(np.mean([r[name] for r in rows]))
        for k in ("edits","indirect_added_tp","indirect_added_fp","indirect_lost_tp","indirect_removed_fp"):
            summary[k] = sum(r[k] for r in rows)
        if key=="R138":
            summary.update(decision="control",reasons="none")
        records.append(dict(**tag,**summary))
        detail.extend(dict(policy=key,mode=mode,**q) for q in strata)
        intervals.extend(dict(policy=key,mode=mode,**q) for q in ci)
    return records,detail,intervals


def run(dest,mode):
    root = base()
    src = root/f"J015-proposals-{mode}"
    seal = verify(src)
    files,held = fit.predictions(root,mode)
    if (seal["source"]!=sources(files) or seal["mode"]!=mode or
            seal["driver"]!=recipe.driver() or seal["plan"]!=recipe.policies(mode)):
        raise ValueError("Unexpected intervention policy")
    files.append(src)
    source = sources(files)
    driver = code(__file__,data,recipe,judge,judge.effects,judge.gates,judge.groups,judge.check)
    dest.mkdir()
    clock,rows,profile = {},defaultdict(list),defaultdict(dict)
    for r in tab(src/"decisions.tsv"):
        sub = profile[r["key"],r["view"]]
        if r["policy"] in sub:
            raise ValueError("Repeated proposal")
        sub[r["policy"]] = r
    if set(profile)!={(k,v) for k in folds.DEV for v in VIEWS}:
        raise ValueError("Missing history")
    for key in folds.DEV:
        with timed(clock,key):
            for obs in data.cases(root,key,mode):
                view = obs.design.view
                p = fit.scores(held,key,view,mode)
                for record in gather(src,obs,profile[key,view],p):
                    rows[record["policy"]].append(record)
    with timed(clock,"screen"):
        results,detail,intervals = screen(rows,mode)
    table(dest/"screen.tsv",results)
    table(dest/"histories.tsv",[r for group in rows.values() for r in group])
    table(dest/"strata.tsv",detail)
    table(dest/"intervals.tsv",intervals)
    if source!=sources(files) or driver!=code(__file__,data,recipe,judge,judge.effects,
                                                judge.gates,judge.groups,judge.check):
        raise ValueError("Changed inputs")
    finish(dest,clock,source,driver,mode=mode,
           screened=[r["policy"] for r in results if r["decision"]=="check_strata"])


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output")
    parser.add_argument("mode",choices=MODES)
    arg = parser.parse_args()
    run(base()/arg.output,arg.mode)
