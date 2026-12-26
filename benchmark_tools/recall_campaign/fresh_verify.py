"""Bind scientific outputs to frozen inputs, candidate screening and independent scorers."""
import argparse
from collections import Counter
import csv
import hashlib
import os
from pathlib import Path

import numpy as np
from common import (ARCHIVE,HERE,REC,PHY,WORKING,read,write,digest,timed,labels,
                    read_groups,frozen,equivalent)
from timed_results import fingerprint,record as timing_record
from confirmation_design import FREEZE,check_build
from reference import BUSCO,Dataset,native_pairs
from screen_combine import cache
from scores import Outcome,fragmentation,group_stats
from panel import rows
from report import table
from official_recall import closure
from benchmark_tools.run_membership_hillclimb import score_orthobench,score_three_kingdoms
from benchmark_tools.audit_three_kingdoms_pair_counts import count


def equality(file,other):
    sha=digest(file)
    if sha!=digest(other):
        raise ValueError("Evidence changed: "+str(file))
    return sha


def inputs(root):
    check_build()
    p=root/"verified.json"
    v=read(p)
    if any(digest(root/file)!=sha for file,sha in v["files"].items()):
        raise ValueError("Stored measurements changed")
    info=read(root/"manifest.json")
    if (info["freeze_sha"]!=FREEZE or not info["recovery"] or
            any(info[k]!=v[k] for k in ("job","dataset","mode")) or
            info["code"]!=read(REC/"frozen01.json")["files"]):
        raise ValueError("Execution metadata conflict")
    if root.parent==REC/"production":
        timing_record(root,pilot=False,freeze=FREEZE)
        scope="matched"
    elif root.parent==REC/"confirmation" and info["scope"]=="accuracy_only":
        scope="accuracy_only"
    else:
        raise ValueError("Unexpected source")
    d,mode=v["dataset"],v["mode"]
    original=frozen(d,mode)
    old=original/"out"
    out=root/"out"
    if (read(original/"manifest.json")["inputs"]!=info["inputs"] or
            info["inputs"]!={f.name:digest(f) for f in (root/"input").iterdir()}):
        raise ValueError("Different proteomes")
    search=fingerprint(original)
    if search!=fingerprint(root):
        raise ValueError("Changed initial hits")
    edges=equality(out/WORKING/"orthohmm_edges.txt",old/WORKING/"orthohmm_edges.txt")
    data=dict(dataset=d,mode=mode,scope=scope,cpus=len(info["cpus"]),job=info["job"],
              receipt=digest(p),search=search,edges=edges)
    if mode=="phy":
        for field,file in (("candidate","phylogeny_candidate_superfamilies.txt"),
                           ("merges","phylogeny_candidate_merges.json"),
                           ("seeds","phylogeny_candidate_seeds.tsv")):
            data[field]=equality(out/WORKING/file,old/WORKING/file)
        data["tree"]=equality(out/PHY/"species_tree.rooted.nwk",old/PHY/"species_tree.rooted.nwk")
        sources=hashlib.sha256()
        for directory,ext in (("gene_trees","*.raw.nwk"),("alignments","*.faa")):
            a=old/PHY/directory
            b=out/PHY/directory
            entries=sorted(x.name for x in a.glob(ext))
            if not entries or entries!=sorted(x.name for x in b.glob(ext)):
                raise ValueError("Different inventory: "+directory)
            for name in entries:
                sources.update(bytes.fromhex(equality(a/name,b/name)))
            data[directory]=len(entries)
        data["upstream"]=sources.hexdigest()
    return data


def projected_groups(root,ids):
    n=len(ids)
    groups=labels(read_groups(root/"out/orthohmm_orthogroups.txt",ids,named=True),n)
    tmp=labels(read_groups(root/"out"/WORKING/"orthohmm_edges_clustered.txt",ids),n)
    if not equivalent(tmp,groups):
        raise ValueError("Inconsistent final groups")
    return groups


def checked_projection(out,ids,sp,g,keys):
    path=out/PHY
    def root_members():
        with (path/"orthohmm_root_hogs.tsv").open() as stream:
            seen=set()
            for r in csv.DictReader(stream,delimiter="\t"):
                if r["root_hog"] in seen:
                    raise ValueError("Repeated root")
                seen.add(r["root_hog"])
                yield [ids[x] for x in r["genes"].split(",")]
    if not equivalent(labels(root_members(),len(g)),g):
        raise ValueError("Named groups differ from roots")
    audit=read(path/"provenance_manifest.json")["family_recovery"]
    if audit["cross_family_confidence"]!="medium":
        raise ValueError("Bad cross-source confidence")
    candidates=labels(read_groups(out/WORKING/"phylogeny_candidate_superfamilies.txt",ids),len(g))
    sizes=np.bincount(candidates)
    events={}
    parent={}
    root={}
    count=0
    with (path/"orthohmm_recovery.tsv").open() as stream:
        for r in csv.DictReader(stream,delimiter="\t"):
            name=r["recovery_family"]
            members=[ids[x] for x in r["genes"].split(",")]
            source=int(r["source_family"].removeprefix("Family"))
            if (len(members)!=sizes[source] or len(set(members))!=len(members)
                    or (candidates[members]!=source).any() or source in parent):
                raise ValueError("Not an intact source")
            if (g[members]!=root.setdefault(name,g[members[0]])).any():
                raise ValueError("Partial parent")
            if events.setdefault(name,r["evidence"])!=r["evidence"]:
                raise ValueError("Source disagreement")
            parent[source]=name
    if (len(set(root.values()))!=len(events) or dict(Counter(events.values()))!=audit["evidence"]
            or len(parent)!=audit["source_families"] or len(events)!=audit["families"]):
        raise ValueError("Inconsistent parent identities")
    # Every predicted pair is in one root. A cross-source pair must have
    # a single declared parent; check completeness without forming a clique.
    source_groups=Counter()
    expected=0
    for source,name in parent.items():
        expected+=source_groups[name]*int(sizes[source])
        source_groups[name]+=int(sizes[source])
    total=np.bincount(g)
    if any(total[root[name]]!=size for name,size in source_groups.items()):
        raise ValueError("Extra genes in recovered root")
    parent_mask=np.zeros(len(sizes),bool)
    parent_mask[list(parent)]=True
    for start in range(0,len(keys),262144):
        x,y=np.divmod(keys[start:start+262144],len(g))
        if np.any((sp[x]==sp[y])|(g[x]!=g[y])):
            raise ValueError("Native call outside recovered family")
        a,b=candidates[x],candidates[y]
        diff=a!=b
        if np.any(diff&~(parent_mask[a]&parent_mask[b])):
            raise ValueError("Missing evidence for pair")
        count+=int(np.count_nonzero(diff))
    if count!=expected or count!=audit["cross_family_pairs"]:
        raise ValueError("Incomplete cross-family projection")
    return dict(evidence=audit["evidence"],cross_family_pairs=count,parents=len(events),choices=audit["root_choices"])


def compare(d,mode,g,keys,dest):
    target=cache(d,"R135",mode)
    if not equivalent(g,target["groups"]):
        raise ValueError("Fresh group partition disagrees with development")
    if mode=="phy" and not np.array_equal(keys,target["keys"]):
        raise ValueError("Native pair identities differ")
    source=read(dest/"checked.json")
    file=Path(source["folder"])/"out/orthohmm_orthogroups.txt"
    expected={r["endpoint"]:r for r in rows(HERE/"R135_scores.tsv")
              if r["mode"]==mode and r["dataset"]==d.name}
    if d.name=="ob":
        result=score_orthobench(ARCHIVE,file)
        official=[result["details"][k]/100 for k in ("precision","recall","f_score")]
        write(dest/"official.json",result)
    if d.name=="three":
        result=score_three_kingdoms(ARCHIVE,file,dest)
        independent=count(BUSCO,file)
        official=[independent[k] for k in ("precision","recall","f_score")]
        if abs(result["scores"]["Three Kingdoms F1"]-official[2])>1e-12:
            raise ValueError("Different BUSCO score")
        write(dest/"official.json",result)
    stats=group_stats(g,d.sp)
    result=[]
    for r in d.refs:
        after=Outcome(r,pairs=keys) if r.qfo and mode=="phy" else Outcome(r,groups=g)
        fields=dict(**after.summary,**stats,**fragmentation(r,g))
        if any(v is not None and float(expected[r.name][k])!=v for k,v in fields.items()):
            raise ValueError("Different benchmark counts or coverage: "+r.name)
        if d.name!="qfo" and not np.allclose(official,after.score,atol=1e-14,rtol=0):
            raise ValueError("Independent audit failed")
        result.append(dict(dataset=d.name,mode=mode,endpoint=r.name,**fields))
    table(dest/"scores.tsv",result)
    if d.name=="qfo" and mode=="seq":
        keys=closure(g,d.sp,stats["cross_pairs"])
    if len(keys):
        return dict(pairs=len(keys),pair_sha=hashlib.sha256(keys).hexdigest())
    return {}


def verify(root,dest,clock):
    with timed(clock,"inputs"):
        log=inputs(root)
        write(dest/"checked.json",dict(folder=str(root),**log))
        d=Dataset(log["dataset"])
        mode=log["mode"]
    with timed(clock,"predictions"):
        g=projected_groups(root,d.ids)
        out=root/"out"
        keys=np.empty(0,np.int64)
        if mode=="phy":
            keys=native_pairs(out/PHY/"orthohmm_pairwise_orthologs.tsv",d.ids,d.sp)
            log.update(checked_projection(out,d.ids,d.sp,g,keys))
    with timed(clock,"score"):
        log.update(compare(d,mode,g,keys,dest))
    write(dest/"audit.json",log)
    write(dest/"verified.json",dict(dataset=d.name,mode=mode,clock=clock,source=digest(__file__),
        job=os.environ["SLURM_JOB_ID"],files={p.name:digest(p) for p in dest.iterdir() if p.is_file()}))
    print("verified",log)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("folder")
    p.add_argument("name")
    p.add_argument("--matched",action="store_true")
    args=p.parse_args()
    dest=REC/"results"/args.name
    dest.mkdir(parents=True)
    verify(REC/("production" if args.matched else "confirmation")/args.folder,dest,{})
