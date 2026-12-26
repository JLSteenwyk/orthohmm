"""R287. Trace simulated relationships through the complete, unsampled event record."""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations
import os
import sys

import numpy as np

from simulate_spaced import trial,baseline
from common import ARCHIVE,REC,WORKING,digest,read,write,timed
from panel import rows
from reference import packed,contains
from report import table
from stress_cli import validate
from benchmark_tools.zombi_truth import event_graph,xml_graph
from benchmark_tools.trace_simulation_oracle_residuals import history_index,common_ancestor


def normalized(graph):
    return {n:(e,tuple(sorted(c))) for n,(e,c) in graph.items()}


def species(node):
    return node.rsplit("_",1)[0]


def describe(graph,paths,extant,x,y):
    a,b = species(x),species(y)
    if a==b:
        raise ValueError("Expected cross-species pair")
    m = common_ancestor(paths,x,y)
    if graph[m][0]=="D":
        # Is the copy carrying x also represented in y's species, and vice versa?
        u,v = (paths[t][paths[t].index(m)+1] for t in (x,y))
        if u==v or a not in extant[u] or b not in extant[v]:
            raise ValueError("Incorrect ancestral daughters")
        both = int(b in extant[u])+int(a in extant[v])
        return False,("reciprocal_loss","one_sided_loss","copies_both")[both],"NA","NA"
    if graph[m][0]!="S":
        raise ValueError("Unknown ancestral event")
    early = []
    late = set()
    for t in (x,y):
        path = paths[t]
        pivot = path.index(m)
        if t==x:
            for j,node in enumerate(path[:pivot]):
                if graph[node][0]=="D":
                    other, = [c for c in graph[node][1] if c!=path[j+1]]
                    early.append(int(a in extant[other])+int(b in extant[other]))
        for node in path[pivot+1:]:
            if graph[node][0]=="D":
                late.add("terminal" if species(node)==species(t) else "internal")
    kind = ("pre_post" if late else "pre") if early else ("post" if late else "none")
    sister = ("absent","asymmetric","both")[early[-1]] if early else "NA"
    post = "mixed" if len(late)>1 else next(iter(late),"none")
    return True,kind,sister,post


@lru_cache(maxsize=32)
def family_history(stage,parent):
    if stage not in ("dev","validation"):
        raise ValueError("Not development-exposed")
    folder = (ARCHIVE/"benchmarks/work/publication_variable_simulation_panel_v2"
              if stage=="dev" else REC/"simulation/validation")
    path = folder/"prepared"/parent/"truth.json"
    truth = read(path)
    native = folder/"native"/parent
    expected = {r["path"]:r["sha256"] for r in truth["inputs"]}
    def verify(name):
        if digest(native/name)!=expected[name]:
            raise ValueError("Event history changed")
        return native/name
    data = {}
    for fam in sorted(truth["families"]):
        graph = event_graph(verify(f"G/Gene_families/{fam}_events.tsv"))
        xml = xml_graph(verify(f"G/Gene_trees/{fam}_rec.xml"))
        if normalized(graph)!=normalized(xml):
            raise ValueError("Event and XML disagree")
        leaves,pairs,paths,desc = history_index(graph)
        prefix = "F"+fam+"__"
        if {prefix+t for t in leaves}!=set(truth["families"][fam]):
            raise ValueError("Extant copy mismatch")
        taxa = {node:{species(t) for t in genes} for node,genes in desc.items()}
        loss = any(k=="L" for k,_ in graph.values())
        for x,y in combinations(sorted(leaves),2):
            if species(x)!=species(y):
                prop = describe(graph,paths,taxa,x,y)
                if prop[0]!=((x,y) in pairs):
                    raise ValueError("Incorrect event classification")
                data[prefix+x,prefix+y] = (*prop,loss)
    if len(truth["ortholog_pairs"])!=sum(v[0] for v in data.values()) or any(
            not data[tuple(sorted(k))][0] for k in truth["ortholog_pairs"]):
        raise ValueError("Parent reference disagreement")
    return data,digest(path)


def history(row,stage,ids,truth):
    condition = row["condition"]
    lineage = "baseline" if condition in {"missing20","uneven_taxa","taxon_count_control"} else condition
    parent = f"{lineage}_{row['seed']}"
    data,stamp = family_history(stage,parent)
    parts = defaultdict(list)
    positives = []
    n = len(ids)
    for (a,b),attrs in data.items():
        if a not in ids or b not in ids:
            continue
        x,y = sorted((ids[a],ids[b]))
        code = x*n+y
        parts[attrs].append(code)
        if attrs[0]:
            positives.append(code)
    if not np.array_equal(np.sort(positives),truth):
        raise ValueError("Sampling changed truth")
    return parent,stamp,{k:np.sort(z) for k,z in parts.items()}


def measure(mode,pre,call,g,can,sp,direct,groups,prior,target):
    n = len(sp)
    universe = np.unique(np.concatenate(list(groups.values())))
    if len(universe)!=sum(len(v) for v in groups.values()):
        raise ValueError("Disjoint pairs required")
    cross = np.union1d(prior,call)
    extra = cross[~contains(universe,cross)]
    if len(extra):
        groups = {**groups,(False,"other_family","NA","NA",False):extra}
    out = []
    for (valid,timing,sister,post,loss),keys in sorted(groups.items()):
        x,y = np.divmod(keys,n)
        old,new = contains(prior,keys),contains(call,keys)
        if (np.any(sp[x]==sp[y]) or not np.all(contains(target,keys)==valid)):
            raise ValueError("Reference partition")
        out.append(dict(mode=mode,ortholog=valid,event=timing,sister=sister,post=post,
            family_loss=loss,opportunities=None if timing=="other_family" else len(keys),
            hit=int(contains(direct,keys).sum()),initial_seq=int((pre[x]==pre[y]).sum()),
            together=int((can[x]==can[y]).sum()),root=int((g[x]==g[y]).sum()),
            control=int(old.sum()),selected=int(new.sum()),added=int((new&~old).sum()),
            removed=int((old&~new).sum())))
    return out


def one(base,row,stage,expected):
    pre,arms,sp,lengths,h,truth = trial.simulated(row,stage,base)
    cp = base/f"{row['condition']}_{row['seed']}"/"seq/out"/WORKING/"high_sensitivity_checkpoint"
    ids = {k:i for i,k in enumerate((cp/"gene_names.txt").read_text().splitlines())}
    q,t = (np.load(cp/f"hit_{field}.npy") for field in ("queries","targets"))
    direct = np.unique(packed(q,t,len(sp)))
    parent,stamp,classes = history(row,stage,ids,truth)
    for mode,(primary,can,control,native) in arms.items():
        plan = trial.rec.RecoveryPlan.prepare(sp,pre,can,lengths,h,phylogenetic=mode=="phy")
        combined,_ = plan.recover(primary)
        if mode=="seq":
            g = trial.cores.separate_cores(combined,sp,h)
            calls = trial.closure(g,sp)
        else:
            g = combined
            extra = trial.extra_pairs(len(sp),primary,g,sp,np.arange(len(g)))
            calls = np.sort(np.r_[native,extra])
        after = trial.summary(calls,truth)
        start = trial.summary(control,truth)
        r = expected.pop((stage,row["condition"],int(row["seed"]),mode))
        for field in ("tp","fp","fn"):
            if int(r[field])!=after[field] or int(r["d_"+field])!=after[field]-start[field]:
                raise ValueError(("R133 mismatch",mode,field,r[field],after[field],r["d_"+field],start[field]))
        data = measure(mode,pre,calls,g,can,sp,direct,classes,control,truth)
        for positive,k in ((True,"tp"),(False,"fp")):
            use = [record for record in data if record["ortholog"]==positive]
            if sum(v["control"] for v in use)!=start[k] or sum(v["selected"] for v in use)!=after[k]:
                raise ValueError("Unaccounted predictions")
        for record in data:
            yield dict(stage=stage,condition=row["condition"],seed=row["seed"],parent=parent,
                       **record,truth=stamp)


def aggregate(records):
    bins = defaultdict(list)
    for r in records:
        for field in ("event","post","sister","family_loss"):
            if field!="event" and not r["ortholog"]:
                continue
            bins[r["stage"],r["condition"],r["mode"],r["ortholog"],field,str(r[field])].append(r)
    result = []
    for (stage,cond,mode,positive,scope,value),a in sorted(bins.items()):
        n = None if value=="other_family" else sum(r["opportunities"] for r in a)
        counters = {f:sum(r[f] for r in a) for f in
                    ("hit","initial_seq","together","root","control","selected","added","removed")}
        result.append(dict(stage=stage,condition=cond,mode=mode,ortholog=positive,scope=scope,kind=value,
            seeds=len({r["seed"] for r in a}),opportunities=n,**counters,
            old_rate=counters["control"]/n if n else None,new_rate=counters["selected"]/n if n else None))
    return result


def run(dest):
    validate()
    parent = REC/"results/R133-dev"
    src = parent/"scores.tsv"
    if digest(src)!=read(parent/"verified.json")["files"][src.name]:
        raise ValueError("Changed R133")
    dest.mkdir()
    expected = {(r["stage"],r["condition"],int(r["seed"]),r["mode"]):r
                for r in rows(src) if r["experiment"]==baseline(r["mode"])}
    records,clock = [],{}
    for stage,base,row in trial.sim_cases():
        with timed(clock,f"{stage}_{row['condition']}_{row['seed']}"):
            records.extend(one(base,row,stage,expected))
    if len(clock)!=105 or expected:
        raise ValueError("Missing panels")
    table(dest/"cases.tsv",records)
    table(dest/"summary.tsv",aggregate(records))
    write(dest/"verified.json",dict(dataset="exposed",clock=clock,job=os.environ["SLURM_JOB_ID"],
        source=digest(__file__),parent=digest(src),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    run(REC/"results"/sys.argv[1])
