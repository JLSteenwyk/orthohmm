"""Conditional call audit, not a method for prediction or a competitor panel.

Use R514..515 and R517 only after checked R330 controls reproduce. Separate
co-membership, pre-filter native tree calls and within-root native calls.
"""
import argparse
import os

import numpy as np
import tree_cross as cross
import paired_competitor as pc
from common import HERE, REC, digest, read, timed, write, task_cpus
from panel import rows
from report import table
from reference import Dataset, contains
from scores import Outcome


def checked(dataset,run,code):
    folder=REC/f"results/{run}-{dataset}"
    item,=(r for r in rows(HERE/f"{run}_jobs.tsv") if r["dataset"]==dataset)
    proof=read(folder/"verified.json")
    if (item["sha256"]!=digest(folder/"verified.json") or proof["code"]!=digest(code)
        or proof["dataset"]!=dataset or any(proof["files"][k]!=digest(folder/k) for k in proof["files"])):
        raise ValueError("Different tree artifact")
    return folder,proof,item["sha256"]


def canonical(groups):
    if len(groups)==0 or groups.min()<0 or groups.max()>=len(groups):
        raise ValueError("Invalid labels")
    first=np.full(len(groups),len(groups),np.int64)
    np.minimum.at(first,groups,np.arange(len(groups)))
    return first[groups]


def inside(keys,groups,source):
    a,b=np.divmod(keys,len(groups))
    if (np.any(np.diff(keys)<=0) or np.any(a>=b) or np.any(a<0) or
        np.any(a>=len(groups)) or np.any(source[a]!=source[b])):
        raise ValueError("Unsorted, duplicate or foreign key")
    return keys[groups[a]==groups[b]]


def movement(left,right):
    common=0
    for i in range(0,len(right),500000):
        common+=int(contains(left,right[i:i+500000]).sum())
    return dict(left=len(left),right=len(right),shared=common,
                lost=len(left)-common,gained=len(right)-common)


def controls(d):
    reference=pc.load()
    found=pc.strata.controls(d)
    native=pc.native(d) if d.name=="qfo" else None
    chosen={(r["endpoint"],r["mode"]):r for r in rows(HERE/"R135_scores.tsv")}
    old={(r["endpoint"],r["mode"]):r for r in rows(HERE/"R330_scores.tsv")}
    outcome={r.name:{} for r in d.refs}
    for mode in ("seq","phy"):
        arm=pc.cache(d,"R135",mode)
        for r in d.refs:
            if r.qfo and mode=="phy":
                oh,of=Outcome(r,pairs=arm["keys"]),Outcome(r,pairs=native)
            else:
                label="OF3_MCL" if mode=="seq" else "OF3_Orthogroups"
                oh,of=Outcome(r,groups=arm["groups"]),Outcome(r,groups=found[label])
            record=pc.scores(mode,r,oh,of,reference,chosen[r.name,mode])
            prev=old[r.name,mode]
            if any(prev[k]!=("NA" if v is None else str(v)) for k,v in record.items()):
                raise ValueError(("Different R330",r.name,mode))
            outcome[r.name][mode]=(oh,of)
    return found,outcome,native


def cross_record(ds,label):
    if label not in ("R515b","R517b"):
        return checked(ds,label,cross.__file__)
    import tree_blocks
    path,verified,stamp=checked(ds,label,tree_blocks.__file__)
    if verified["method"]!=digest(cross.__file__):
        raise ValueError("Different reconciliation source")
    if label=="R515b":
        _,control,_=checked("ob",label,tree_blocks.__file__)
        if control["method"]!=verified["method"] or control["guide"]!="of":
            raise ValueError("OrthoBench preflight absent")
    return path,verified,stamp


def predictions(d,found,of="R515",oh="R517"):
    source=found["OF3_MCL"]
    root,proof,pin=checked(d.name,"R514",cross.source.__file__)
    metadata=dict(np.load(root/"source.npz"))
    if (not np.array_equal(canonical(metadata["family"]),canonical(source))
        or proof["source"]["order"]!=digest(d.checkpoint/"gene_names.txt")
        or proof["source"]["owners"]!=digest(d.checkpoint/"gene_to_species.npy")):
        raise ValueError("Mismatched order or substrate")
    stamps={"R514":pin}
    sets={}
    for label,guide in ((of,"of"),(oh,"oh")):
        path,verified,stamps[label]=cross_record(d.name,label)
        if verified["guide"]!=guide or verified["source"]!=pin:
            raise ValueError("Different tree source")
        data=dict(np.load(path/"predictions.npz"))
        g=data["groups"]
        if (len(g)!=len(source) or not np.array_equal(g,canonical(g))
            or not np.array_equal(source[g],source)):
            raise ValueError("Inconsistent partition")
        for name in ("reference","guarded"):
            data[name+"_filtered"]=inside(data[name],g,source)
        sets[guide]=data
    return metadata,sets,stamps


def changes(d,sets,native):
    a,b=sets["of"],sets["oh"]
    gl,gr=a["groups"],b["groups"]
    # A changed partition can retain a minimum identifier in one piece.
    same=(gl==gr)
    affected=np.unique(np.r_[gl[~same],gr[~same]])
    unchanged=same&~np.isin(gl,affected)
    yield dict(axis="guide",mode="groups",left=int(np.unique(gl).size),
               right=int(np.unique(gr).size),shared=int(np.unique(gl[unchanged]).size),
               changed_membership=int((~unchanged).sum()))
    for mode in ("reference","guarded","reference_filtered","guarded_filtered"):
        yield dict(axis="guide",mode=mode,**movement(a[mode],b[mode]))
        if native is not None:
            yield dict(axis="OF3_native_to_cross_of",mode=mode,**movement(native,a[mode]))
    for guide,data in sets.items():
        for suffix in ("","_filtered"):
            yield dict(axis=guide,mode="reference_to_guarded"+suffix,
                       **movement(data["reference"+suffix],data["guarded"+suffix]))


def partition(positive,oh,of,in_candidate,in_source):
    unique=of&~oh
    if np.any((oh|of)&~positive):
        raise ValueError("Unexpected positive")
    yield "all",positive
    yield "shared",oh&of
    yield "OH_only",oh&~of
    yield "OF_only",unique
    yield "both_missed",positive&~(oh|of)
    yield "OF_only_in_candidate",unique&in_candidate
    yield "OF_only_outside_candidate",unique&~in_candidate
    yield "OF_only_outside_source",unique&~in_source


def analyze(r,control,candidate,metadata,sets):
    oh,of=control["phy"]
    _,mcl=control["seq"]
    x,y=r.x,r.y
    fam=metadata["family"]
    if not np.array_equal(r.eligible&r.positive&(fam[x]==fam[y]),mcl.tp):
        raise ValueError("Source mismatch")
    multi=metadata["size"]>metadata["richness"]
    trees=(metadata["numbers"]>=0)&multi&(metadata["richness"]>1)
    tree=mcl.tp&trees[fam[x]]
    can=r.eligible&(candidate[x]==candidate[y])
    scores=[]
    allocation=[]
    for guide,data in sets.items():
        hypotheses={"groups":Outcome(r,groups=data["groups"])}
        if r.qfo:
            hypotheses.update((mode,Outcome(r,pairs=keys)) for mode,keys in data.items() if mode!="groups")
        for name,result in hypotheses.items():
            if np.any(result.tp&~mcl.tp):
                raise ValueError("Impossible assignment outside source family")
            if name.endswith("_filtered"):
                raw=hypotheses[name.removesuffix("_filtered")]
                if not (np.array_equal(raw.pred&hypotheses["groups"].pred,result.pred)
                        and result.fp<=raw.fp):
                    raise ValueError("Filter anomaly")
            source=dict(endpoint=r.name,guide=guide,mode=name)
            for tag,original in (("R135_phy",oh),("OF3_phy",of),("OF3_MCL",mcl)):
                scores.append(dict(**source,control=tag,**result.summary,**result.change(original)))
            for scope,mask in partition(r.positive,oh.tp,of.tp,can,mcl.tp):
                allocation.append(dict(**source,scope=scope,n=int(mask.sum()),
                    eligible=int((mask&r.eligible).sum()),mcl=int((mask&mcl.tp).sum()),
                    multiple_tree=int((mask&tree).sum()),candidate=int((mask&can).sum()),
                    retained=int((mask&result.tp).sum()),in_tree=int((mask&tree&result.tp).sum()),
                    in_candidate=int((mask&can&result.tp).sum()),
                    families=int(np.unique(r.fi[mask&result.tp]).size)))
    return scores,allocation


def run(ds,dest,of="R515",oh="R517"):
    cross.source.validate()
    if task_cpus()!=1:
        raise ValueError("Require one CPU")
    dest.mkdir()
    clock={}
    with timed(clock,"controls"):
        d=Dataset(ds)
        found,control,native=controls(d)
        candidate=d.groups("candidate")
    with timed(clock,"paired_tree"):
        metadata,sets,stamps=predictions(d,found,of,oh)
        table(dest/"changes.tsv",list(changes(d,sets,native)))
    scores,allocation=[],[]
    for r in d.refs:
        with timed(clock,r.name):
            summary,parts=analyze(r,control[r.name],candidate,metadata,sets)
            scores.extend(summary)
            allocation.extend(parts)
    table(dest/"scores.tsv",scores)
    table(dest/"allocation.tsv",allocation)
    write(dest/"verified.json",dict(dataset=ds,job=os.environ["SLURM_JOB_ID"],clock=clock,
          source=stamps,code=digest(__file__),controls=digest(HERE/"R330_scores.tsv"),
          files={p.name:digest(p) for p in dest.iterdir()}))


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("dataset")
    parser.add_argument("run")
    parser.add_argument("--of",choices=("R515","R515b"),default="R515")
    parser.add_argument("--oh",choices=("R517","R517b"),default="R517")
    args=parser.parse_args()
    run(args.dataset,REC/"results"/args.run,args.of,args.oh)
