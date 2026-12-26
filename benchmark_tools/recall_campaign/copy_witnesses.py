"""R373. Could a surviving alternative explain a failed disjoint-clade proposal?

Truth-dependent diagnostic, never an inference rule. Distinguish competing
copies *inside* a proposed group from those in external families and taxa.
"""
from collections import Counter, defaultdict
import os
import sys

import numpy as np
# Freeze the application before loading legacy benchmark scripts.
import orthohmm.orthohmm
import leidenalg._c_leiden
from combined_review import from_encoded
from common import REC,WORKING,digest,read,timed,write
from marker_reach import load_accuracy_checkpoint
from report import table
from rival_review import records
from stress_cli import validate


def neighbors(pairs):
    adj = defaultdict(set)
    for x,y in pairs:
        if x!=y:
            adj[x].add(y)
            adj[y].add(x)
    return adj


def classify(x,y,g,sp,rel,hit,calls):
    """A witness for x is a true ortholog of x but not a co-ortholog of y."""
    if sp[x]==sp[y] or g[x]==g[y]:
        raise ValueError("Not a cross-taxon, cross-group pair")
    whole = {int(g[x]),int(g[y])}
    out = dict()
    for i,j in ((x,y),(y,x)):
        oth = rel[i]-rel[j]-{i,j}
        slot = {k for k in oth if sp[k]==sp[j]}
        third = {k for k in oth if sp[k]!=sp[j]}
        for key,part in (("same",slot),("other",third)):
            for zone,ids in (("within",{k for k in part if g[k] in whole}),
                             ("outside",{k for k in part if g[k] not in whole})):
                f = key+"_"+zone
                for suffix,a in (("",ids),("_hit",ids&hit[i]),("_native",ids&calls[i])):
                    name = f+suffix
                    out[name] = out.get(name,0)+int(bool(a))
    common = (rel[x]&rel[y])-{x,y}
    only_x,only_y = rel[x]-common-{y},rel[y]-common-{x}
    # A distinct competing track in the same *third* species for both ends.
    def two(left,right):
        return bool({sp[k] for k in left}&{sp[k] for k in right})
    return dict(**out,both_tracks=two(only_x,only_y),
                both_hits=two(only_x&hit[x],only_y&hit[y]),
                both_calls=two(only_x&calls[x],only_y&calls[y]),
                common=bool(common),common_hit=bool(common&hit[x]&hit[y]),
                common_call=bool(common&calls[x]&calls[y]))


def panels():
    for prior in (True,False):
        for stage,row,root,overlay,ctl,result in records(prior,[]):
            if (result is None)!=(ctl["status"]!="complete"):
                raise ValueError("Different admission")
            if result is None:
                continue
            p = overlay/"placements.npz"
            if digest(p)!=result["projection"] or digest(row["truth"])!=row["truth_sha256"]:
                raise ValueError("Mismatched input")
            cp = root/"out"/WORKING/"high_sensitivity_checkpoint"
            names,sp,x,y,_ = load_accuracy_checkpoint(cp)
            ids = {v:i for i,v in enumerate(names)}
            truth = read(row["truth"])
            target = {tuple(sorted((ids[a],ids[b]))) for a,b in truth["ortholog_pairs"]}
            n = len(ids)
            with np.load(p) as z:
                groups,final = z["original"],z["final"]
                extra = from_encoded(z["extra"],n)
                native = from_encoded(z["native"],n)
            if (n!=len(names) or len(sp)!=n or len(target)!=truth["ortholog_pair_count"]
                or len(extra&target)!=int(result["d_tp"]) or len(extra-target)!=int(result["d_fp"])
                or native&extra or len({final[u] for u,v in extra})!=int(result["joins"])):
                raise ValueError("Different precision or coverage")
            yield (dict(stage=stage,seed=row["seed"],condition=row["condition"]),root,
                   groups,final,sp,extra,native,target,x,y)


def describe(g,final,sp,extra,native,target,x,y):
    rel,hit,calls = neighbors(target),neighbors(zip(x.tolist(),y.tolist())),neighbors(native)
    member = defaultdict(set)
    for i,k in enumerate(g):
        member[int(k)].add(i)
    joins = defaultdict(list)
    for a,b in sorted(extra):
        if final[a]!=final[b]:
            raise ValueError("Disconnected join")
        joins[int(final[a])].append((a,b))
    for group,pairs in sorted(joins.items()):
        p,q = sorted({int(g[k]) for pair in pairs for k in pair})
        size = len(member[p])*len(member[q])
        all_genes = member[p]|member[q]
        if {k for pair in pairs for k in pair}!=all_genes:
            raise ValueError("Missing gene")
        bad = sum(pair not in target for pair in pairs)
        stats = [classify(a,b,g,sp,rel,hit,calls) for a,b in pairs]
        for truth in (True,False):
            selected = [r for pair,r in zip(pairs,stats) if (pair in target)==truth]
            if not selected:
                continue
            for key in selected[0]:
                yield dict(group=group,correct=truth,genes=len(all_genes),taxa=len({sp[t] for t in all_genes}),
                    possible=size,called=len(pairs),wrong=bad,witness=key,n=len(selected),
                    one=sum(r[key]>=1 for r in selected),two=sum(r[key]>=2 for r in selected),
                    join_one=sum(r[key]>=1 for r in stats),join_two=sum(r[key]>=2 for r in stats))


def run(dest):
    build = validate()
    dest.mkdir()
    clock,aggregate,per_case = {},defaultdict(Counter),[]
    spec = {}
    for name,folder,*data in panels():
        experiment = name["stage"]+"_"+name["condition"]+"_"+str(name["seed"])
        with timed(clock,experiment):
            detail = list(describe(*data))
            if detail:
                table(dest/(experiment+".tsv"),detail)
            for a in detail:
                for level in ("all",name["stage"]):
                    k = level,a["correct"],a["witness"]
                    aggregate[k].update(dict(total=a["n"],one=a["one"],two=a["two"],
                        any_one=a["n"]*bool(a["join_one"]),any_two=a["n"]*bool(a["join_two"]),
                        contributors=1,joins_one=int(bool(a["join_one"])),joins_two=int(bool(a["join_two"]))))
            per_case.append(dict(**name,extra=len(data[3]),correct=len(data[3]&data[5]),
                             wrong=len(data[3]-data[5])))
            spec[experiment] = digest(folder/"status.json")
    if (build!=validate() or len(per_case)!=60 or len(spec)!=60 or sum(r["wrong"] for r in per_case)!=250 or
            sum(r["correct"] for r in per_case)!=18929):
        raise ValueError("Lost attempt")
    table(dest/"cases.tsv",per_case)
    table(dest/"opportunities.tsv",[dict(stage=s,correct=good,witness=k,**r)
                    for (s,good,k),r in sorted(aggregate.items())])
    write(dest/"verified.json",dict(dataset="exposed",job=os.environ["SLURM_JOB_ID"],
          clock=clock,source=digest(__file__),inputs=spec,files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
