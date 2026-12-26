"""R510. Conditional within-pillar agreement; out-of-pillar edges are unlabelled."""
from collections import Counter
from itertools import combinations
import os
import sys
from pathlib import Path

import numpy as np

import synteny_run as run
from common import HERE,REC,digest,read,timed,write
from panel import rows
from report import table
from timed_results import fingerprint
from benchmark_tools.simulation_method_outputs import load_predictions
from benchmark_tools.simulation_conditions import group_pairs
from benchmark_tools.audit_ob_orthofinder_provenance import canonical,read_groups

MODES=("seq","phy")
NAMES={(False,"seq"):"orthohmm_high_sensitivity",(False,"phy"):"orthohmm_satellite_v2",
       (True,"seq"):"orthofinder_sequence_only",(True,"phy"):"orthofinder_full"}
SLICES=("high","all","high_clean")
SCOPES=("pooled","single_single","one_duplicated","both_duplicated")
BLOCK=50


def inventory(dataset):
    folder,expected,stamp=run.inputs(dataset)
    genes=list(rows(folder.parent/"mapping.tsv"))
    names=[v["gene"] for v in genes]
    ids={g:i for i,g in enumerate(names)}
    if names!=[f"G{i:07d}" for i in range(len(ids))]:
        raise ValueError("Repeated or missing label")
    fields={k:np.array([r[k] for r in genes],dtype) for k,dtype in
        (("species",int),("site",int),("track",int),("repair",int),("confidence",float))}
    owners={g:f"S{fields['species'][i]:02d}" for i,g in enumerate(names)}
    actual={}
    for file in folder.iterdir():
        with file.open() as f:
            for line in f:
                if line.startswith(">"):
                    g=line[1:].strip()
                    if g in actual:
                        raise ValueError("Ambiguous inventory")
                    actual[g]=file.stem
    if owners!=actual:
        raise ValueError("Different genome labels")
    return ids,fields,owners,expected,stamp


def reference_pairs(site,species,track,repair,confidence):
    n=len(site)
    if (not n or set(np.unique(site))!=set(range(int(site.max())+1)) or
        not set(np.unique(track))<={0,1}):
        raise ValueError("Invalid index")
    index=np.argsort(site,kind="stable")
    offsets=np.r_[0,np.cumsum(np.bincount(site))]
    pairs=[]
    for a,b in zip(offsets[:-1],offsets[1:]):
        take=index[a:b]
        if (len(set(zip(species[take],track[take])))!=len(take)
            or len(set(confidence[take]))!=1):
            raise ValueError("Duplicate track or unresolved confidence")
        pairs.extend((x,y) for x,y in combinations(take,2) if species[x]!=species[y])
    x,y=np.array(pairs,np.int64).T
    w=int(species.max())+1
    mult=site*w+species
    copies=np.bincount(mult)[mult]
    return dict(keys=x*n+y,site=site[x],positive=track[x]==track[y],
                high=confidence[x]>=.95,clean=(repair[x]+repair[y])==0,
                duplicates=copies[x]+copies[y]-2)


def compare_controls(path,ds,arm,mode,expected,parent):
    stamp=digest(path/"verified.json")
    saved=read(path/"verified.json")
    if any(digest(path/k)!=v for k,v in saved["files"].items()):
        raise ValueError("Changed CLI record")
    meta=read(path/"manifest.json")
    measured=read(path/"resources.json")
    review=read(path/"validation.json")
    if (meta["runner"]!=digest(run.__file__) or meta["source"]!=parent
        or any(r["dataset"]!=ds or r["arm"]!=arm or r["mode"]!=mode for r in (meta,saved))
        or measured["exit"] or measured["oom_kills"] or measured["affinity_violations"]
        or len(set(meta["cores"]))!=run.CORES or meta["memory"]!=run.MEMORY
        or saved["job"]!=meta["job"] or meta["inputs"]!=expected):
        raise ValueError("Unverified transfer")
    method,cmd=run.command(arm,mode,path,meta["command"][0])
    if (method!=meta["method"] or meta["command"]!=cmd or cmd[0] not in meta["tools"]
        or meta["monitor"]!=digest(run.tools.__file__)):
        raise ValueError("Unexpected method")
    run.check_files(path,expected,meta)
    run.tools.check_cli_settings(path,meta,run.CORES)
    outcome=run.tools.validate(path,method)
    if arm!="of":
        outcome["primary"]=fingerprint(path)
    if outcome!=review:
        raise ValueError("Different predictions")
    times=("wall_s","cpu_s","other_busy_cores","task_memory_peak_bytes","peak_rss_bytes")
    return dict(run=path.name,arm=arm,mode=mode,job=saved["job"],sha256=stamp,
                manifest=digest(path/"manifest.json"),validation=digest(path/"validation.json"),
                groups=review["groups"],partition=review["partition"],hits=review.get("primary"),
                **{k:measured[k] for k in times})


def packed(calls,ids):
    n=len(ids)
    k=np.fromiter((min(ids[a],ids[b])*n+max(ids[a],ids[b]) for a,b in calls),np.int64)
    values=np.unique(k)
    return values,len(k)-len(values)


def outputs(path,arm,mode,ids,owners):
    target=path/"out"
    if arm=="of":
        folder,=target.glob("Results_*")
        members=folder/"Orthogroups/Orthogroups.txt"
    else:
        members=target/"orthohmm_orthogroups.txt"
    groups=canonical(read_groups(members,True),ids)
    labels=np.empty(len(ids),np.int64)
    for j,group in enumerate(groups):
        for key in group:
            labels[ids[key]]=j
    calls,_=load_predictions(NAMES[arm=="of",mode],target,owners,sorted(set(owners.values())))
    keys,repeats=packed(calls,ids)
    if arm!="of" and repeats:
        raise ValueError("Duplicate OrthoHMM calls")
    membership,extra=packed(group_pairs(groups,owners),ids)
    if extra or mode=="seq" and not np.array_equal(keys,membership):
        raise ValueError("Unexpected closure")
    scopes={"membership":(membership,0)}
    if mode=="phy":
        scopes["native"]=(keys,repeats)
    return labels,scopes


def rates(tp,fp,fn,tn):
    ratio=lambda a,b:a/b if b else None
    return dict(tp=tp,fp=fp,fn=fn,tn=tn,precision=ratio(tp,tp+fp),recall=ratio(tp,tp+fn),
                f1=ratio(2*tp,2*tp+fp+fn),fpr=ratio(fp,fp+tn),fnr=ratio(fn,tp+fn))


def masks(probe):
    for subset in SLICES:
        select=np.ones(len(probe["keys"]),bool)
        if subset!="all":
            select&=probe["high"]
        if subset=="high_clean":
            select&=probe["clean"]
        yield subset,select


def summaries(probe,pred,control):
    positive=probe["positive"]
    for subset,select in masks(probe):
        for i,name in enumerate(SCOPES):
            include=select if not i else select&(probe["duplicates"]==i-1)
            yes,no=include&positive,include&~positive
            count=lambda expr:int(np.count_nonzero(expr))
            metric=rates(*[count(m) for m in (yes&pred,no&pred,yes&~pred,no&~pred)])
            tp_add,fp_add=[count(m&pred&~control) for m in (yes,no)]
            incr=tp_add+fp_add
            yield dict(subset=subset,scope=name,n=count(include),**metric,
                   retained_tp=count(yes&pred&control),retained_fp=count(no&pred&control),
                   added_tp=tp_add,added_fp=fp_add,lost_tp=count(yes&~pred&control),
                   removed_fp=count(no&~pred&control),marginal_precision=tp_add/incr if incr else None)


def diagnostics(fields,labels,keys,observed,repeats):
    n=len(labels)
    a,b=np.divmod(keys,n)
    if not (np.all(a<b) and np.all(fields["species"][a]!=fields["species"][b])
        and int(observed.sum())==int((fields["site"][a]==fields["site"][b]).sum())):
        raise ValueError("Wrong eligibility")
    one=fields["site"]*2+fields["track"]
    mask=fields["confidence"]>=.95
    edges=set(zip(labels[mask],one[mask],strict=True))
    degree=Counter(i for _,i in edges)
    granularity=Counter(g for g,_ in edges)
    return dict(predicted=len(keys),repeated_rows=repeats,within_scope=int(observed.sum()),
            unlabelled=int(len(keys)-observed.sum()),proteins=n,covered=len(np.unique(np.r_[a,b])),
            outside_groups=int((labels[a]!=labels[b]).sum()),groups=int(labels.max()+1),
            singletons=int((np.bincount(labels)==1).sum()),high_tracks=len(degree),
            split_high_tracks=sum(v>1 for v in degree.values()),
            multiple_high_track_groups=sum(v>1 for v in granularity.values()))


def apply(dataset,dest):
    dest.mkdir()
    clock={}
    with timed(clock,"reference"):
        ids,fields,owners,expected,parent=inventory(dataset)
        probe=reference_pairs(**fields)
        if len(np.unique(probe["keys"]))!=len(probe["keys"]):
            raise ValueError("Repeated within-site pair")
    scores,info,receipts=[],[],[]
    arrays={}
    for arm in run.ARMS:
        for mode in MODES:
            name=run.ARMS[arm]+"-"+dataset+"-"+mode
            path=REC/"results"/name
            with timed(clock,name):
                receipt=compare_controls(path,dataset,arm,mode,expected,parent)
                receipts.append(receipt)
                labels,outputs_=outputs(path,arm,mode,ids,owners)
                arrays[arm+"_"+mode+"_groups"]=labels
                for kind,(keys,repeats) in outputs_.items():
                    tag=dict(arm=arm,mode=mode,endpoint=kind)
                    active=np.isin(probe["keys"],keys)
                    record=diagnostics(fields,labels,keys,active,repeats)
                    if record["groups"]!=receipt["groups"]:
                        raise ValueError("Wrong group count")
                    info.append(dict(**tag,**record))
                    stem="_".join((arm,mode,kind))
                    arrays[stem]=active
                    arrays[stem+"_pairs"]=keys
                    prior=arrays["_".join(("original",mode,kind))]
                    scores.extend(dict(**tag,**r) for r in summaries(probe,active,prior))
    if len({r["hits"] for r in receipts if r["arm"]!="of"})!=1:
        raise ValueError("Changed primary search on transfer")
    np.savez_compressed(dest/"decisions.npz",**probe,**arrays)
    table(dest/"sources.tsv",receipts)
    table(dest/"census.tsv",info)
    table(dest/"scores.tsv",scores)
    write(dest/"verified.json",dict(dataset=dataset,job=os.environ["SLURM_JOB_ID"],clock=clock,
        source=parent,code=digest(__file__),files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    apply(sys.argv[1],REC/"results"/sys.argv[2])
