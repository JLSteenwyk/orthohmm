"""Paired D controls, search diagnostics and opportunity counts; never candidate scores."""
import argparse
from collections import defaultdict
from itertools import product
from statistics import mean

import numpy as np

from common import timed
import development_selection as sel
from joint_evidence import base,code,finish,sources,verify
from joint_scores import tab
from report import table


def grouped(rows,keys):
    result = defaultdict(list)
    for r in rows:
        result[tuple(r[k] for k in keys)].append(r)
    for idx in sorted(result):
        yield dict(zip(keys,idx)),result[idx]


def sums(rows,names):
    return {k:sum(int(r[k]) for r in rows) for k in names.split()}


def precedents(root):
    refs = sel.controls(root/"J003-main")
    rows,paired = [],[]
    for mode,space in product(sel.MODES,("observed","shared")):
        ds = {a:[refs[k,v,mode,a,space] for k,v in sel.WINDOWS] for a in ("control","R138")}
        for arm,data in ds.items():
            for field in ("all","scale","view"):
                for key,items in grouped(data,() if field=="all" else (field,)):
                    means = {k:mean(float(r[k]) for r in items)
                             for k in (*sel.gates.RATIOS,"coverage","founder_p","founder_r")}
                    rows.append(dict(mode=mode,scope=space,arm=arm,by=field,
                        level=key.get(field,"all"),histories=len(set(r["key"] for r in items)),
                        observations=len(items),**means,
                        **sums(items,"tp fp fn fp_ancestral fp_recent fp_unrelated fn_same_root "
                              "fn_same_candidate fn_earlier_group fn_connected fn_hit fn_no_primary_hit")))
        for metric in (*sel.gates.RATIOS,"coverage","founder_p","founder_r"):
            delta = [float(t[metric])-float(s[metric]) for s,t in zip(ds["control"],ds["R138"],strict=True)]
            hist = np.asarray(delta).reshape((len(sel.DEV),len(sel.VIEWS))).mean(axis=1)
            draws = sel.gates.weights(len(hist))@hist
            lo,hi = np.quantile(draws,[.025,.975])
            paired.append(dict(mode=mode,scope=space,metric=metric,delta=mean(hist),lower=lo,upper=hi,
                          positive=int((hist>0).sum()),negative=int((hist<0).sum())))
    return refs,rows,paired


def ceilings(root,refs):
    def index(stage,name,qualifier,what):
        all_rows = tab(root/stage/(name+".tsv"))
        lookup = sel.unique((r for r in all_rows if r[qualifier]==what),("mode","key","view"))
        if set(lookup)!=set(product(sel.MODES,sel.DEV,sel.VIEWS)):
            raise ValueError("Unexpected search cases")
        return lookup
    tiny = sel.unique(tab(root/"J004-scope/ceiling.tsv"),("mode","key","view"))
    prior = index("J007-main","ceiling","scope","linked")
    exact = index("J011-main","direct","scope","all")
    maxreach = index("J011-main","reach","threshold","0.0001")
    remote = index("J013-main","reach","recipe","2_r4_8")
    screen,fill = {},{}
    for k in sel.DEV:
        screen.update(sel.unique((r for r in tab(root/f"J012b-{k}/screen.tsv")
                                   if r["recipe"]=="2_r4_8"),("mode","key","view")))
        fill.update(sel.unique(tab(root/f"J013b-{k}/evidence.tsv"),("mode","key","view")))
    summaries = []
    for idx,a in prior.items():
        mode,key,view = idx
        base = refs[key,view,mode,"R138","observed"]
        c,x,g,h,s,d = (grid[idx] for grid in (tiny,exact,maxreach,remote,screen,fill))
        fn = int(a["fn"])
        if (a["fn"]!=base["fn"] or a["fp"]!=base["fp"] or x["fn"]!=a["fn"]
                or c["fn"]!=a["fn"] or h["missed"]!=a["fn"] or h["outside"]!=a["outside_fn"]
                or g["outside"]!=a["outside_fn"] or h["old"]!=a["possible_add_tp"]
                or int(h["unreached"])+int(h["additional"])!=int(h["outside"])
                or x["prefilter"]!=g["added_tp"] or s["primary_candidates"]!=d["prior_candidates"]
                or sum(int(x[q]) for q in ("significant","prefilter","scored_weak","unseen_weak"))!=fn):
            raise ValueError("Inconsistent reach accounting")
        summaries.append(dict(mode=mode,scale=base["scale"],fp=a["fp"],fn=a["fn"],
                        boundary_add=c["possible_add_tp"],boundary_cut=c["possible_cut_fp"],
                        linked_add=h["old"],linked_cut=a["possible_cut_fp"],
                        significant=x["significant"],prefilter=x["prefilter"],scored_weak=x["scored_weak"],
                        unseen_weak=x["unseen_weak"],blind_fp=g["added_fp"],outside=h["outside"],
                        exhaustive_reach=g["bounded"],new_reach=h["additional"],still_outside=h["unreached"],
                        prior=s["primary_candidates"],nominations=s["directed"],completion=d["additional"]))
    result = []
    for tag,rows in grouped(summaries,("mode","scale")):
        counts = sums(rows," ".join(s for s in rows[0] if s not in tag))
        result.append(dict(**tag,**counts,screen_overhead=counts["nominations"]/counts["prior"],
                           fill_overhead=counts["completion"]/counts["prior"]))
    return result


def events_and_drop(root,refs):
    events = list(tab(root/"J007-main/events.tsv"))
    if set((r["mode"],r["key"],r["view"]) for r in events)!=set(product(sel.MODES,sel.DEV,sel.VIEWS)):
        raise ValueError("Missing endpoint diagnosis")
    mark = []
    for tag,items in grouped(events,("mode","key","view")):
        row = refs[tag["key"],tag["view"],tag["mode"],"R138","observed"]
        sel.exact(row,sums(items,"tp fp fn"))
    for tag,items in grouped(events,("mode","kind")):
        mark.append(dict(**tag,**sums(items,"tp fp fn")))
    detection = []
    for tag,items in grouped(tab(root/"J003-main/signal.tsv"),("view",)):
        values = [float(r["correlation"]) for r in items if r["correlation"]!="NA"]
        if (set(r["key"] for r in items)!=set(sel.DEV) or len(items)!=8
                or len(values)!=(8 if tag["view"] in ("dropout","both") else 0)):
            raise ValueError("Disrupted matched observation controls")
        detection.append(dict(**tag,correlation=mean(values) if values else None,
                 minimum_anchors=min(int(r["min_anchors"]) for r in items),
                 **{k:mean(float(r[k]) for r in items) for k in ("mae","bias","sd_estimate")}))
    return mark,detection


def run(dest):
    root = base()
    dest.mkdir()
    groups = [root/p for p in ("J003-main","J004-scope","J007-main","J011-main","J013-main","J013-parity")]
    clock = {}
    source = sources(groups)
    driver = code(__file__,sel,sel.gates)
    with timed(clock,"receipts"):
        for folder in groups:
            seal = verify(folder)
            if seal["source"]!=sources([root/k for k in seal["source"]]):
                raise ValueError("Changed evidence")
            if "keys" in seal and tuple(seal["keys"])!=sel.DEV:
                raise ValueError("Subset summary")
        for key in sel.DEV:
            for stage in ("J012b","J013b"):
                if verify(root/f"{stage}-{key}")["key"]!=key:
                    raise ValueError("Changed original")
    with timed(clock,"tables"):
        refs,summary,paired = precedents(root)
        scope = ceilings(root,refs)
        events,drop = events_and_drop(root,refs)
        for table_name,rows in (("controls",summary),("recovery",paired),("access",scope),
                           ("events",events),("detection",drop)):
            table(dest/(table_name+".tsv"),rows)
    if driver!=code(__file__,sel,sel.gates) or source!=sources(groups):
        raise ValueError("Changed inputs")
    finish(dest,clock,source,driver,keys=sel.DEV)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output")
    args = p.parse_args()
    run(base()/args.output)
