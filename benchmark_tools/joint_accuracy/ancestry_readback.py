"""J010. Verify each event witness, then evaluate native pair and membership endpoints."""
import argparse
from collections import defaultdict

import numpy as np

from common import timed
from joint_evidence import base,code,finish,sources,verify
import joint_effects as effects
import joint_gates as gates
import joint_groups as groups
import joint_scores as scoring
from report import table
from witness_extract import MODES,VIEWS
import witness_cases as folds
import ancestry_cases as data
import ancestry_check as check
import ancestry_execute as execute
from ancestry_features import SETS
import ancestry_propose as algo


def independent(obs,partition,calls,added,dropped):
    keep = set(obs.calls)-set(dropped)
    final = keep|set(added)
    if len(final)!=len(obs.calls)+len(added)-len(dropped):
        raise ValueError("Invalid edit cardinality")
    names,truth,owners = obs.names,obs.case.truth,obs.case.owners
    root = dict(zip(names,partition))
    after = {tuple(sorted([names[i],names[j]])) for i,j in (divmod(k,len(names)) for k in final)}
    if any(root[a]!=root[b] or owners[a]==owners[b] for a,b in after):
        raise ValueError("Illegal orthology")
    if obs.design.mode=="seq" and after!=scoring.grouped(root,owners):
        raise ValueError("Sequence groups do not recreate calls")
    d = obs.design
    if set(d.code()[calls])!=final.intersection(d.code()):
        raise ValueError("Predicted relationships incomplete")
    return scoring.measures(after,truth,owners)


def tag(obs):
    d = obs.design
    return dict(key=d.key,view=d.view,mode=d.mode,taxa=obs.rates["taxa"],
                scale=obs.rates["rate"],clustered=obs.rates["clustered"])


def expected(mode):
    result = {"R138":dict(policy="R138",mode=mode,method="none",scope="none",t=0.,b=0.)}
    for m in SETS[mode]:
        for scope,t,b in algo.POLICIES:
            k = algo.policy_name(m,scope,t,b)
            result[k] = dict(policy=k,mode=mode,method=m,scope=scope,t=t,b=b)
    return result


def collateral(calls,prior,truth,p,t,b):
    # A joint edit may require calls disfavored by their individual affinity.
    signed = execute.opt.affinity(p,prior,t,b)
    added = calls&~prior&(signed<=0)
    lost = ~calls&prior&(signed>=0)
    return dict(indirect_added_tp=int((added&truth).sum()),indirect_added_fp=int((added&~truth).sum()),
                indirect_lost_tp=int((lost&truth).sum()),indirect_removed_fp=int((lost&~truth).sum()))


def evaluate(obs,spec,predicted,profile,scores):
    d = obs.design
    pair = effects.Counter(obs)
    base = pair.base
    founder = groups.founders(obs)
    before = groups.compare(founder,d.group)
    pair_codes = d.code()
    truth = effects.member(pair_codes,obs.truth)
    geometry = {s:algo.prepare(d,s) for s in algo.SCOPES}
    for name,row in spec.items():
        if name=="R138":
            result = d.group
            calls = d.called
            edits = 0
        else:
            r = profile[name]
            result,events = predicted[name]
            if (r["key"]!=d.key or r["view"]!=d.view or r["mode"]!=d.mode or
                    r["method"]!=row["method"] or r["scope"]!=row["scope"] or
                    any(float(r[k])!=row[k] for k in ("t","b"))):
                raise ValueError("Unexpected selection or ordering")
            edits = check.verify(d,geometry[row["scope"]],result,events)
            if edits!=int(r["replaced"]) or (edits>0)!=(float(r["gain"])>0):
                raise ValueError("Unverified replacement")
            calls = np.where(events==-2,d.called,events>=0)
        added = pair_codes[calls&~d.called]
        dropped = pair_codes[~calls&d.called]
        scored = pair.compare(added,dropped)
        if name=="R138" or (row["t"]==.5 and row["b"]==0. and row["scope"]=="linked"):
            numerical = independent(obs,result,calls,added,dropped)
            if any(scored[k]!=numerical[k] for k in base):
                raise ValueError("Inconsistent independent score")
        if name=="R138" and any(scored[k]!=v for k,v in base.items()):
            raise ValueError("Control drift")
        roots = groups.compare(founder,result)
        roots.update({"d_"+k:roots[k]-before[k] for k in ("gene_p","gene_r","gene_f1","fragmented","mixed")})
        p = scores[row["method"]] if name!="R138" else d.called.astype(float)
        induced = collateral(calls,d.called,truth,p,row["t"] if name!="R138" else .5,row["b"])
        yield dict(policy=name,**tag(obs),edits=edits,**scored,**roots,**induced)


def gather(src,obs,profile,scores):
    d = obs.design
    spec = expected(d.mode)
    with np.load(src/f"{d.key}-{d.view}.npz",allow_pickle=False) as a:
        names,partitions,events = a["names"],a["groups"],a["events"]
        if (set(names)!=set(spec)-{"R138"} or len(set(names))!=len(names) or
                set(profile)!=set(names) or len(partitions)!=len(events) or len(events)!=len(names)):
            raise ValueError("Incomplete saved grid")
        results = dict(zip(names,zip(partitions,events)))
    yield from evaluate(obs,spec,results,profile,scores)


def screen(by_policy,mode):
    spec = expected(mode)
    if set(spec)!=set(by_policy):
        raise ValueError("Missing intervention")
    records,detail,intervals = [],[],[]
    for key,tag in spec.items():
        rows = by_policy[key]
        summary,strata,ci = gates.screen(rows,folds.DEV)
        for name in ("gene_p","gene_r","gene_f1","d_gene_p","d_gene_r","d_gene_f1","d_mixed","d_fragmented"):
            summary[name] = float(np.mean([r[name] for r in rows]))
        summary["edits"] = sum(r["edits"] for r in rows)
        for k in ("indirect_added_tp","indirect_added_fp","indirect_lost_tp","indirect_removed_fp"):
            summary[k] = sum(r[k] for r in rows)
        if key=="R138":
            summary.update(decision="control",reasons="none")
        elif mode=="phy" and tag["method"]!="tree":
            summary["decision"] = "ablation"
        records.append(dict(**tag,**summary))
        detail.extend(dict(policy=key,mode=mode,**q) for q in strata)
        intervals.extend(dict(policy=key,mode=mode,**q) for q in ci)
    return records,detail,intervals


def run(dest,mode):
    root = base()
    src = root/f"J009-{mode}"
    seal = verify(src)
    inputs,held = execute.predictions(root,mode)
    if seal["source"]!=sources(inputs) or seal["mode"]!=mode or seal["driver"]!=execute.driver():
        raise ValueError("Unexpected projection provenance")
    inputs.append(src)
    source = sources(inputs)
    driver = code(__file__,data,check,effects,gates,groups,scoring)
    dest.mkdir()
    clock,rows,profile = {},defaultdict(list),defaultdict(dict)
    for r in scoring.tab(src/"decisions.tsv"):
        sub = profile[r["key"],r["view"]]
        if r["policy"] in sub:
            raise ValueError("Repeated proposal")
        sub[r["policy"]] = r
    if set(profile)!={(k,v) for k in folds.DEV for v in VIEWS}:
        raise ValueError("Missing developmental history")
    for key in folds.DEV:
        with timed(clock,key):
            for obs in data.cases(root,key,mode):
                scores = {name:np.load(held[key]/f"{key}-{obs.design.view}-{name}.npy",allow_pickle=False)
                          for name in SETS[mode]}
                for record in gather(src,obs,profile[key,obs.design.view],scores):
                    rows[record["policy"]].append(record)
    with timed(clock,"screen"):
        results,detail,intervals = screen(rows,mode)
    table(dest/"screen.tsv",results)
    table(dest/"histories.tsv",[r for group in rows.values() for r in group])
    table(dest/"strata.tsv",detail)
    table(dest/"intervals.tsv",intervals)
    if sources(inputs)!=source or driver!=code(__file__,data,check,effects,gates,groups,scoring):
        raise ValueError("Changed inputs")
    finish(dest,clock,source,driver,mode=mode,
           screened=[r["policy"] for r in results if r["decision"]=="check_strata"])


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output")
    parser.add_argument("mode",choices=MODES)
    args = parser.parse_args()
    run(base()/args.output,args.mode)
