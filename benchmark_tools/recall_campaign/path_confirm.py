"""R931. Rederive every match from the graph and audit the newly scored incidences."""
from collections import Counter, defaultdict
from itertools import product
import os
import shutil
import sys

import numpy as np

from common import HERE, REC, digest, task_cpus, timed, write
from endpoint_tables import values, keyed
from family_exchange import fingerprint
import path_trial as src
from report import table
from scores import flatten
from validation_register import records


def recount(n,contacts,links,signals,rule):
    if rule not in src.alg.RULES:
        raise ValueError("Unknown intervention")
    veto = set() if rule in ("plain","unvetoed") else set(links[signals[:,1]>0])
    sx = dict(plain=0,clean=0,two=1,clique=2,path=3,unvetoed=3)[rule]
    eligible = {int(c):int(k) for c,k,(votes,_,_,level) in zip(contacts,links,signals,strict=True)
                if k not in veto and int(votes>=2)+int(level)>=sx}
    scores = Counter(eligible.values())
    alternatives = defaultdict(list)
    for code,m in scores.items():
        a,b = divmod(code,n)
        alternatives[a].append((m,b))
        alternatives[b].append((m,a))
    mutual = {}
    for a,ranking in alternatives.items():
        ranking.sort(reverse=True)
        if len(ranking)==1 or ranking[0][0]!=ranking[1][0]:
            mutual[a]=ranking[0][1]
    chosen = {a*n+b for a,b in mutual.items() if a<b and mutual.get(b)==a}
    direct = [c for c,k in eligible.items() if k in chosen]
    info = dict(eligible=len(eligible),proposals=len(scores),matches=len(chosen),direct=len(direct))
    return np.array(sorted(chosen),np.int64),np.array(sorted(direct),np.int64),info


def reconstruct(g,calls,sp,choice):
    n = len(g)
    participants = set(np.r_[choice//n,choice%n].tolist())
    members = defaultdict(list)
    for i,x in enumerate(g.tolist()):
        if x in participants:
            members[x].append(i)
    extra = []
    result = g.copy()
    for k in choice.tolist():
        a,b = divmod(k,n)
        if not (a<b and a in participants and b in participants and members[a] and members[b]
                and len(members[a])+len(members[b])<=200 and set(sp[members[a]]).isdisjoint(sp[members[b]])):
            raise ValueError("Invalid assignment")
        participants.difference_update((a,b))
        result[members[b]]=a
        extra.extend(min(i,j)*n+max(i,j) for i,j in product(members[a],members[b]))
    add = np.array(sorted(extra),np.int64)
    keys = np.unique(np.r_[calls,add])
    if len(keys)!=len(calls)+len(add) or participants:
        raise ValueError("Invalid update")
    return np.searchsorted(np.unique(result),result),keys,add


def accrual(ref,added,direct):
    """Additions by family. Store half incidences only for cross-family BUSCO errors."""
    on = set(map(int,direct))
    extra = set(map(int,added))
    if not on<=extra:
        raise ValueError("Missing supporting edge")
    n = ref.n
    count = 1 if ref.name=="VGNC" else len(ref.families)
    events = np.zeros((count,2,2))
    used = set()
    def observe(i,key,true,w=1.):
        events[i,int(key not in on),int(not true)]+=w
        used.add(key)
    for e in np.flatnonzero(ref.eligible):
        key = int(ref.keys[e])
        if key in extra:
            observe(0 if ref.name=="VGNC" else ref.fi[e],key,ref.positive[e])
    if ref.name=="OrthoBench":
        by = defaultdict(list)
        for i,locus in ref.groups.items():
            for v in locus:
                by[v].append(i)
        for key in extra:
            a,b = divmod(key,n)
            for x,y in ((a,b),(b,a)):
                for fi in by.get(x,()):
                    if y not in ref.groups[fi] and y not in ref.excluded[fi]:
                        observe(fi,key,False)
    elif ref.name=="VGNC":
        coverage = {(ref.sp[x],name) for x,name in ref.vgnc.items()}
        for key in extra:
            a,b = divmod(key,n)
            fa,fb = ref.vgnc.get(a),ref.vgnc.get(b)
            if (fa!=fb and ref.sp[a]!=ref.sp[b] and
                    (ref.sp[a],fb) in coverage and (ref.sp[b],fa) in coverage):
                observe(0,key,False)
    elif ref.name=="Three Kingdoms":
        for key in extra:
            a,b = divmod(key,n)
            ia,ib = ref.owner.get(a),ref.owner.get(b)
            if ia is not None and ib is not None and ia!=ib:
                observe(ia,key,False,.5)
                observe(ib,key,False,.5)
    else:
        if not ref.macro:
            raise ValueError("Unknown product")
    return events,len(used & on),len(used-on)


def verify_units(ref,events,units,row):
    before,after = [np.array([[float(x[prefix+k]) for k in ("tp","fp","fn")] for x in units])
                    for prefix in ("old_","")]
    increments = events.sum(axis=1)
    expected = np.column_stack([increments,-increments[:,0]])
    if (not np.array_equal(after-before,expected) or np.any(after<0)
            or flatten(ref,after)!=values(row)):
        raise ValueError("Family increments or scores differ")
    old, = records("R668_scores",configuration="OrthoHMM2-Phy",endpoint=ref.name,arm="recovery")
    for data,base in ((before,old),(after,row)):
        counts = [int(base[k]) for k in ("tp","fp","fn")]
        if not np.array_equal(data.sum(0),counts) or flatten(ref,data)!=values(base):
            raise ValueError("Incorrect endpoint")
    w = np.array([float(r["weight"]) for r in units])
    if not np.array_equal(w,ref.weights if ref.name!="VGNC" else [1.]):
        raise ValueError("Unit weights differ")
    for i,name in enumerate(("direct","induced")):
        if not np.array_equal(events[:,i].sum(0),[int(row[name+"_"+k]) for k in ("tp","fp")]):
            raise ValueError("Contribution assignment")
    if ref.name in ("SwissTrees","OrthoBench","Three Kingdoms"):
        anchor = keyed(records("R668_units",configuration="OrthoHMM2-Phy",endpoint=ref.name),"index")
        raw = [[float(anchor[str(i),][k]) for k in ("tp","fp","fn","weight")] for i in range(len(anchor))]
        if not np.array_equal(np.column_stack([before,w]),raw):
            raise ValueError("Scoring units differ from R668")
    return (w@events[:,0],w@events[:,1])


def data_inputs(ds):
    folder,ticket,source = src.verified("R930",ds)
    d,g,prior,_,proof,hits = src.baseline(ds)
    if (ticket["code"]!=digest(src.__file__) or ticket["method"]!=digest(src.alg.__file__) or
            ticket["sources"]!=proof or ticket["hits"]!=hits or ticket["lock"]!=src.alg.LOCK):
        raise ValueError("Different allocation inputs")
    graph, = records("R930_graph",dataset=ds)
    with np.load(folder/"graph.npz") as file:
        store = {k:file[k] for k in file.files}
    pairs,keys,counts = (store[k] for k in ("contacts","groups","signals"))
    if (any(fingerprint(z)!=graph[k+"_hash"] for z,k in ((keys,"link"),(pairs,"pair"),(counts,"witness")))
            or len(pairs)!=len(np.unique(pairs)) or not np.array_equal(keys,src.alg.packed(g[pairs//d.n],g[pairs%d.n],d.n))):
        raise ValueError("Graph linkage")
    return d,g,prior,store,(pairs,keys,counts),source


def run(label):
    _,ds = label.split("-")
    if (task_cpus()!=1 or shutil.disk_usage(REC).free<200*2**30 or
            digest(HERE/"PATH_QUARTETS.md")!=src.alg.LOCK):
        raise ValueError("Protocol or budget")
    dest = REC/"results"/label
    dest.mkdir()
    clock,checks,parts = {},[],[]
    with timed(clock,"inputs"):
        d,g,prior,store,graph,source = data_inputs(ds)
        families = keyed(records("R930_units",dataset=ds),"rule","endpoint","index")
    for name in src.alg.RULES:
        with timed(clock,name):
            a, = records("R930_audit",dataset=ds,rule=name)
            choice,direct,counts = recount(d.n,*graph,name)
            if (any(int(a[k])!=v for k,v in counts.items()) or not np.array_equal(choice,store[name+"_groups"])
                    or not np.array_equal(direct,store[name+"_support"])):
                raise ValueError("Decision differs")
            groups,keys,added = reconstruct(g,prior,d.sp,choice)
            hashes = dict(membership=groups,pairs=keys,additions=added,joins=choice,support=direct)
            if any(fingerprint(v)!=a[k] for k,v in hashes.items()) or len(added)!=int(a["added"]):
                raise ValueError("Predictions differ")
            for ref in d.refs:
                header = dict(rule=name,endpoint=ref.name)
                row, = records("R930_scores",**header)
                cases,u,v = accrual(ref,added,direct)
                family = [families[name,ref.name,str(i)] for i in range(len(cases))]
                supported,implied = verify_units(ref,cases,family,row)
                if not (u==int(row["direct_scored"]) and v==int(row["induced_scored"])
                        and u+v==int(row["added_scored"])==len(added)-int(row["added_unscored"])):
                    raise ValueError("Unlabelled additions")
                checks.append(dict(**header,**counts,added=len(added),verified_units=len(cases),
                                   direct_labelled=u,induced_labelled=v,
                                   direct_w_tp=supported[0],direct_w_fp=supported[1],
                                   induced_w_tp=implied[0],induced_w_fp=implied[1],
                                   **dict(zip(("precision","recall","f1"),values(row)))))
                parts.extend(dict(**header,index=i,direct_tp=direct_tp,direct_fp=direct_fp,
                                  induced_tp=induced_tp,induced_fp=induced_fp)
                             for i,((direct_tp,direct_fp),(induced_tp,induced_fp)) in enumerate(cases))
    if len(parts)!=len(families):
        raise ValueError("Incomplete readback")
    for name,rows in (("checks",checks),("parts",parts)):
        table(dest/(name+".tsv"),rows)
    write(dest/"verified.json",dict(job=os.environ["SLURM_JOB_ID"],dataset=ds,lock=src.alg.LOCK,
          clock=clock,code=digest(__file__),trial=source,files={f.name:digest(f) for f in dest.iterdir()}))


if __name__=="__main__":
    run(sys.argv[1])
